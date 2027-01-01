//! Electrons and holes in semiconductors, compared with exact solutions.

use std::path::Path;

use weakform_model::{OscillatingResult, Simulation};

const CHARGE: f64 = 1.602_176_634e-19;
const VACUUM: f64 = 8.854_187_818_8e-12;
/// At 300 K.
const THERMAL: f64 = 1.380_649e-23 * 300.0 / CHARGE;

/// Close to silicon. The density of electrons and holes without doping is [`intrinsic`].
const MATERIAL: &str = "
    [material.si]
    relative_permittivity = 11.7
    band_gap = 1.12
    electron_affinity = 4.05
    conduction_states = 2.8e25
    valence_states = 3e25
    electron_mobility = 0.1
    hole_mobility = 0.04
    ";

fn intrinsic() -> f64 {
    (2.8e25f64 * 3e25).sqrt() * (-1.12 / (2.0 * THERMAL)).exp()
}

/// Results at the end.
fn solve(text: &str) -> Vec<f64> {
    let mut simulation = Simulation::new(text, Path::new(""), &[]).unwrap();
    let (solutions, _) = simulation.run(None, |_| ()).unwrap();
    let state = &solutions.last().unwrap().state;
    let results = simulation.results(state).unwrap();
    results.into_iter().map(|(_, value)| value).collect()
}

fn assert_close(value: f64, exact: f64, tolerance: f64) {
    let error = (value / exact - 1.0).abs();
    assert!(
        error < tolerance,
        "{value:e} instead of {exact:e}: {error:.1e}"
    );
}

/// The mesh of triangles is irregular, but the potentials are linear.
#[test]
fn a_doped_plate_is_a_resistor() {
    for statistics in ["boltzmann", "fermi"] {
        let results = solve(&format!(
            "
            [geometry]
            [sketch]
            a = point 0, 0
            b = point 3e-6, 0
            c = point 3e-6, 1e-6
            d = point 0, 1e-6
            sides = line a, b
            right = line b, c
            top = line c, d
            left = line d, a
            plate = domain sides, right, top, left
            [mesh]
            size = 2.5e-7
            [semiconductor]
            donors = 1e22
            statistics = {statistics}
            [semiconductor.left]
            voltage = 0.2
            [semiconductor.right]
            voltage = 0
            [results]
            current = reaction(left): current
            back = reaction(right): current
            density = at(1e-6, 5e-7): Jx
            {MATERIAL}
            "
        ));
        let exact = CHARGE * 0.1 * 1e22 * 0.2 / 3e-6;
        assert_close(results[0], exact * 1e-6, 1e-6);
        assert_close(results[1], -exact * 1e-6, 1e-6);
        assert_close(results[2], exact, 1e-6);
    }
}

/// In equilibrium, the field follows from the potential by one integration. With the same doping
/// on both sides, the potential at the junction is halfway.
#[test]
fn the_field_of_a_junction() {
    let results = solve(&format!(
        "
        [geometry]
        interval = -1e-6, 1e-6
        [domains]
        p = -1e-6, 0
        n = 0, 1e-6
        [mesh]
        divisions = 1000
        [semiconductor]
        [semiconductor.p]
        acceptors = 1e23
        [semiconductor.n]
        donors = 1e23
        [semiconductor.x_min]
        voltage = 0
        [semiconductor.x_max]
        voltage = 0
        [results]
        field = min: Ex
        current = max: abs(Jnx) + abs(Jpx)
        {MATERIAL}
        "
    ));
    let ratio = 1e23 / (2.0 * intrinsic());
    let level = ratio.asinh();
    let sum = 2.0 * intrinsic() * level.cosh();
    let square =
        2.0 * CHARGE * THERMAL / (11.7 * VACUUM) * (1e23 * level - sum + 2.0 * intrinsic());
    // The field is that in the middle of the cells at the junction.
    let distance = 1e-9;
    let exact = square.sqrt() - CHARGE * 1e23 / (11.7 * VACUUM) * distance;
    assert_close(results[0], -exact, 1e-3);
    assert!(results[1] < 1e-6);
}

/// Light makes pairs everywhere, which disappear at traps, at a contact on one side and on the
/// surface of the other. The density of the few holes is linear in the light.
#[test]
fn light_on_a_plate_with_a_poor_surface() {
    let results = solve(&format!(
        "
        [geometry]
        interval = 0, 2e-5
        [mesh]
        divisions = 200
        [semiconductor]
        donors = 1e22
        generation = 1e22
        [semiconductor.x_min]
        voltage = 0
        [semiconductor.x_max]
        surface_recombination = 100, 30
        [results]
        middle = at(1e-5): holes
        surface = at(2e-5): holes
        {MATERIAL}
        electron_lifetime = 3e-6
        hole_lifetime = 1e-6
        "
    ));
    let diffusivity = 0.04 * THERMAL;
    let length = (diffusivity * 1e-6f64).sqrt();
    let steady = 1e22 * 1e-6;
    let (sinh, cosh) = ((2e-5 / length).sinh(), (2e-5 / length).cosh());
    let speed = diffusivity / length;
    let factor =
        (steady * speed * sinh - 30.0 * steady * (1.0 - cosh)) / (speed * cosh + 30.0 * sinh);
    let exact = |x: f64| steady * (1.0 - (x / length).cosh()) + factor * (x / length).sinh();
    assert_close(results[0], exact(1e-5), 1e-3);
    assert_close(results[1], exact(2e-5), 1e-3);
}

/// Far from contacts, all pairs disappear where light creates them, or later without light.
#[test]
fn strong_light_and_its_end() {
    let model = |generation: &str, study: &str| {
        solve(&format!(
            "
            [geometry]
            interval = 0, 1e-3
            [mesh]
            divisions = 100
            [semiconductor]
            donors = 1e22
            generation = {generation}
            [semiconductor.x_min]
            voltage = 0
            [results]
            electrons = at(1e-3): electrons
            holes = at(1e-3): holes
            lost = at(1e-3): recombination
            {MATERIAL}
            radiative_recombination = 1e-16
            auger_recombination = 2e-39, 1e-39
            {study}
            "
        ))
    };
    let results = model("1e31", "");
    // Bisection for the density of holes
    let lost = |p: f64| {
        let n = p + 1e22;
        n * p * (1e-16 + 2e-39 * n + 1e-39 * p)
    };
    let mut range = [0.0, 1e25];
    for _ in 0..100 {
        let middle = 0.5 * (range[0] + range[1]);
        range[usize::from(lost(middle) > 1e31)] = middle;
    }
    assert_close(results[1], range[0], 1e-4);
    assert_close(results[0], range[0] + 1e22, 1e-4);
    assert_close(results[2], 1e31, 1e-4);

    // Few holes disappear at a constant rate.
    let study = "
            [study]
            end = 3e-6
            start = stationary
            tolerance = 1e-4
            ";
    let results = model("1e22*max(0, 1 - 1e12*t)", study);
    let rate = 1e22 * (1e-16 + 2e-39 * 1e22);
    assert_close(results[1], 1e22 / rate * f64::exp(-3e-6 * rate), 1e-2);
}

/// Without charges in the oxide, the voltage between the metal and the silicon is divided
/// between both, and the field at the surface follows from the potential there.
#[test]
fn a_gate_on_an_insulator() {
    let voltages = [-1.0, 0.5, 2.0];
    for voltage in voltages {
        let results = solve(&format!(
            "
            [geometry]
            interval = 0, 5e-7
            [domains]
            oxide = 0, 1e-8
            bulk = 1e-8, 5e-7
            [mesh]
            size = 2.5e-10
            [material.oxide]
            domains = oxide
            relative_permittivity = 3.9
            [semiconductor]
            [semiconductor.bulk]
            acceptors = 1e23
            [semiconductor.x_min]
            gate = {voltage}
            work_function = 4.1
            [semiconductor.x_max]
            voltage = 0
            [results]
            field = at(5e-9): Ex
            {MATERIAL}
            domains = bulk
            "
        ));
        let ni = intrinsic();
        let deep = -(1e23 / (2.0 * ni)).asinh();
        let holes = ni * (-deep).exp();
        let electrons = ni * deep.exp();
        // The field in the oxide for a change of the potential in units of the thermal voltage
        let field = |bend: f64| {
            let square =
                holes * ((-bend).exp() - 1.0) + electrons * (bend.exp() - 1.0) + 1e23 * bend;
            let square = 2.0 * CHARGE * THERMAL / (11.7 * VACUUM) * square;
            bend.signum() * square.sqrt() * 11.7 / 3.9
        };
        // The work function of silicon
        let middle = 4.05 + 1.12 / 2.0 + THERMAL * (2.8e25f64 / 3e25).ln() / 2.0;
        let work = middle - THERMAL * deep;
        let total = voltage - 4.1 + work;
        let mut range = [-60.0, 60.0];
        for _ in 0..100 {
            let bend = 0.5 * (range[0] + range[1]);
            let sum = bend * THERMAL + 1e-8 * field(bend);
            range[usize::from(sum > total)] = bend;
        }
        assert_close(results[0], field(range[0]), 3e-3);
    }
}

/// With a high mobility, only the barrier limits the current.
#[test]
fn emission_over_a_barrier() {
    let material = MATERIAL.replace("electron_mobility = 0.1", "electron_mobility = 1000");
    for voltage in [0.15, -0.5] {
        let results = solve(&format!(
            "
            [geometry]
            interval = 0, 1e-6
            [mesh]
            divisions = 1000
            [semiconductor]
            donors = 1e22
            [semiconductor.x_min]
            schottky = 0.6
            voltage = {voltage}
            [semiconductor.x_max]
            voltage = 0
            [results]
            current = reaction(x_min): current
            back = reaction(x_max): current
            {material}
            "
        ));
        // The constant of Richardson follows from the density of states.
        let (boltzmann, planck) = (1.380_649e-23, 6.626_070_15e-34);
        let energy = boltzmann * 300.0;
        let mass = planck * planck * (1.4e25f64).powf(2.0 / 3.0) / (std::f64::consts::TAU * energy);
        let emitted = 2.0 * std::f64::consts::TAU * CHARGE * mass * energy.powi(2) / planck.powi(3)
            * (-0.6 / THERMAL).exp();
        let exact = emitted * (f64::exp(voltage / THERMAL) - 1.0);
        assert_close(results[0], exact, 1e-2);
        assert_close(results[1], -exact, 1e-2);
    }
}

const DIODE: &str = "
    [geometry]
    interval = -2e-6, 2e-6
    [domains]
    p = -2e-6, 0
    n = 0, 2e-6
    [mesh]
    divisions = 800
    [semiconductor]
    [semiconductor.p]
    acceptors = 1e23
    [semiconductor.n]
    donors = 1e22
    ";

/// The law of Shockley for what diffuses between the edges of the depleted layer and contacts.
/// Without recombination, a conductance at low frequencies is proportional to the current.
#[test]
fn the_current_of_a_diode() {
    let currents = [0.35, 0.45].map(|voltage| {
        let results = solve(&format!(
            "{DIODE}
            [semiconductor.x_min]
            voltage = {voltage}
            [semiconductor.x_max]
            voltage = 0
            [results]
            anode = reaction(x_min): current
            cathode = reaction(x_max): current
            {MATERIAL}
            "
        ));
        assert_close(results[0], -results[1], 1e-5);
        results[0]
    });
    assert_close(currents[1] / currents[0], f64::exp(0.1 / THERMAL), 0.02);
    let ni = intrinsic();
    let built_in = THERMAL * (1e23 * 1e22 / (ni * ni)).ln();
    let width = |voltage: f64| {
        let drop = built_in - voltage - 2.0 * THERMAL;
        (2.0 * 11.7 * VACUUM * drop / CHARGE * (1.0 / 1e23 + 1.0 / 1e22)).sqrt()
    };
    let depleted = width(0.35);
    let [of_p, of_n] = [1e22, 1e23].map(|other| 2e-6 - depleted * other / 1.1e23);
    let exact = CHARGE
        * THERMAL
        * ni
        * ni
        * (0.1 / (1e23 * of_p) + 0.04 / (1e22 * of_n))
        * (f64::exp(0.35 / THERMAL) - 1.0);
    assert_close(currents[0], exact, 0.03);

    let text = format!(
        "{DIODE}{MATERIAL}
        [semiconductor.x_min]
        voltage = 0.35 + oscillating(1e-3)
        [semiconductor.x_max]
        voltage = 0
        [results]
        anode = reaction(x_min): current
        [study]
        frequency = 1
        operating_point
        "
    );
    let mut simulation = Simulation::new(&text, Path::new(""), &[]).unwrap();
    let (solutions, _) = simulation.run(None, |_| ()).unwrap();
    let oscillation = solutions[0].oscillation.as_ref().unwrap();
    let results = simulation.oscillating_results(oscillation).unwrap();
    let OscillatingResult::Wave {
        mean, amplitude, ..
    } = results[0].1
    else {
        panic!("no oscillation");
    };
    assert_close(mean, currents[0], 1e-6);
    assert_close(amplitude, currents[0] * 1e-3 / THERMAL, 0.02);
}

/// Everything that a current loses is heat, also where pairs disappear.
#[test]
fn a_diode_becomes_warm() {
    let results = solve(&format!(
        "{DIODE}
        [semiconductor.x_min]
        voltage = 0.9
        [semiconductor.x_max]
        voltage = 0
        [heat]
        [heat.x_min]
        convection = 1e8, 300
        [heat.x_max]
        temperature = 300
        [results]
        current = reaction(x_min): current
        hottest = max: T
        left = at(-2e-6): T
        right = reaction(x_max): T
        {MATERIAL}
        conductivity = 5
        electron_lifetime = 1e-9
        hole_lifetime = 1e-9
        "
    ));
    assert!(results[1] > 300.1);
    let removed = 1e8 * (results[2] - 300.0) - results[3];
    assert_close(removed, 0.9 * results[0], 0.01);
}

/// Different materials with the same potential of electrons and holes carry no current.
#[test]
fn different_materials_in_equilibrium() {
    let results = solve(&format!(
        "
        [geometry]
        interval = 0, 2e-7
        [domains]
        wide = 0, 1e-7
        narrow = 1e-7, 2e-7
        [mesh]
        divisions = 100
        [material.wide]
        domains = wide
        relative_permittivity = 12
        band_gap = 1.5
        electron_affinity = 3.8
        conduction_states = 5e23
        valence_states = 1e25
        electron_mobility = 0.4
        hole_mobility = 0.02
        [semiconductor]
        statistics = fermi
        [semiconductor.wide]
        donors = 1e24
        [semiconductor.narrow]
        acceptors = 1e24
        [semiconductor.x_min]
        voltage = 0
        [semiconductor.x_max]
        voltage = 0
        [results]
        current = max: abs(Jnx) + abs(Jpx)
        field = max: abs(Ex)
        {MATERIAL}
        domains = narrow
        "
    ));
    assert!(results[0] < 1e-3, "{}", results[0]);
    assert!(results[1] > 1e6);
}

/// An organic solar cell of three layers, computed by five programs in ref. Du2026. Four of them
/// agree within 0.4 %.
#[test]
fn a_solar_cell_agrees_with_other_programs() {
    let currents = |voltage: f64| {
        // Doped so much that the Fermi level is 0.045 eV from the band in both outer layers.
        let results = solve(&format!(
            "
            [parameters]
            thermal = {THERMAL}
            [geometry]
            interval = 0, 145e-9
            [domains]
            electron_side = 0, 5e-9
            blend = 5e-9, 125e-9
            hole_side = 125e-9, 145e-9
            [mesh]
            size = 1e-9
            [material.contacts]
            domains = electron_side, hole_side
            band_gap = 1.28
            electron_affinity = 4.2
            conduction_states = 1e26
            valence_states = 1e26
            relative_permittivity = 3
            electron_mobility = 1e-3/thermal
            hole_mobility = 1e-3/thermal
            [material.blend]
            domains = blend
            band_gap = 1.28
            electron_affinity = 4.2
            conduction_states = 1e26
            valence_states = 1e26
            relative_permittivity = 3
            electron_mobility = 3.9e-9/thermal
            hole_mobility = 3.9e-9/thermal
            radiative_recombination = 1.7e-17
            [semiconductor]
            statistics = fermi
            [semiconductor.electron_side]
            donors = 1.656e25
            [semiconductor.hole_side]
            acceptors = 1.656e25
            [semiconductor.blend]
            generation = 1.358e28
            [semiconductor.x_min]
            voltage = 0
            [semiconductor.x_max]
            voltage = {voltage}
            [results]
            current = reaction(x_min): current
            "
        ));
        results[0]
    };
    // In A/m2, those of Driftfusion. COMSOL gives the same within 0.002 %.
    assert_close(currents(0.0), 253.5936, 5e-3);
    assert_close(0.7236 * currents(0.7236), 167.02997, 5e-3);
    // The voltage without a current is 0.84867.
    assert!(currents(0.84867 * 0.995) > 0.0 && currents(0.84867 * 1.005) < 0.0);
}
