//! Equations along coordinates besides those in space, compared with exact solutions.

use std::f64::consts::PI;
use std::path::Path;

use weakform_model::Simulation;

fn solve(text: &str) -> Vec<(String, f64)> {
    let simulation = Simulation::new(text, Path::new(""), &[]);
    let mut simulation = simulation.unwrap_or_else(|e| panic!("{e}"));
    let solution = simulation.run(None, |_| ());
    let (solutions, _) = solution.unwrap_or_else(|e| panic!("{e}"));
    let last = solutions.last().unwrap();
    simulation.results(&last.state).unwrap()
}

fn check(results: &[(String, f64)], name: &str, expected: f64, tolerance: f64) {
    let (_, value) = results.iter().find(|(n, _)| n == name).unwrap();
    println!("{name}: {value} instead of {expected}, limit {tolerance}");
    assert!((value - expected).abs() <= tolerance * expected.abs());
}

fn line(divisions: usize, rest: &str) -> String {
    format!("[geometry]\ninterval = 0, 1\n[mesh]\ndivisions = {divisions}\n{rest}")
}

/// A first-order reaction in spheres, and diffusion between them.
#[test]
fn pellets_consume_what_reaches_them() {
    let results = solve(&line(
        10,
        "[inner.a]
        range = 0, 1
        shape = sphere
        divisions = 4
        order = 4
        [equation.gas]
        flux = -gas_x
        source = -9*mean_a(c)
        [equation.gas.x_min]
        value = 1
        [equation.c]
        inner = a
        inner_flux = -c_a
        source = -9*c
        [equation.c.a_max]
        value = gas
        [results]
        gas = at(1): gas
        inside = at(1): mean_c
        surface = at(1): at_a(c, 1)",
    ));
    let used = 3.0 / 9.0 * (3.0 / 3_f64.tanh() - 1.0);
    let gas = 1.0 / (9.0 * used).sqrt().cosh();
    check(&results, "gas", gas, 1e-4);
    check(&results, "inside", used * gas, 1e-4);
    check(&results, "surface", gas, 1e-4);
}

/// Something spreads into a sphere from its surface.
#[test]
fn a_sphere_fills_from_its_surface() {
    let results = solve(&line(
        1,
        "[inner.a]
        range = 0, 1
        shape = sphere
        divisions = 4
        order = 4
        [equation.c]
        inner = a
        storage = 1
        inner_flux = -c_a
        [equation.c.a_max]
        value = 1
        [study]
        end = 0.05
        tolerance = 1e-5
        [results]
        c = average: mean_a(c)",
    ));
    let terms = (1..40).map(|n| f64::from(n * n));
    let missing: f64 = terms.map(|n| (-n * PI * PI * 0.05).exp() / n).sum();
    check(&results, "c", 1.0 - 6.0 / (PI * PI) * missing, 1e-3);
}

/// Sizes grow by `1 + r/2`, so that `r + 2` rises exponentially.
#[test]
fn particles_grow() {
    let results = solve(&line(
        1,
        "[inner.r]
        range = 0, 4
        divisions = 40
        order = 3
        [equation.n]
        inner = r
        storage = 1
        inner_flux = n*(1 + 0.5*r)
        initial = sin(pi*min(r, 1))^4
        [study]
        end = 0.5
        tolerance = 1e-4
        [results]
        number = average: integral_r(n)
        length = average: integral_r(r*n)
        square = average: integral_r(n^2)",
    ));
    let growth = 0.25_f64.exp();
    check(&results, "number", 0.375, 1e-6);
    check(&results, "length", 0.375 * (2.5 * growth - 2.0), 1e-3);
    check(&results, "square", 35.0 / 128.0 / growth, 1e-2);
}

/// Twice the exponential integral of order 3: the part of diffuse radiation that passes a slab.
fn passing(thickness: f64) -> f64 {
    let count = 20_000;
    let cosines = (0..count).map(|i| (f64::from(i) + 0.5) / f64::from(count));
    let sum: f64 = cosines.map(|c| c * (-thickness / c).exp()).sum();
    2.0 * sum / f64::from(count)
}

/// Radiation from a hot medium, and through two of different thickness.
#[test]
fn radiation_crosses_a_slab() {
    let results = solve(&line(
        100,
        "[inner.s]
        directions = 16
        [equation.I]
        inner = s
        flux = sx*I
        source = 1 - I
        [results]
        q = at(1): integral_s(sx*I)",
    ));
    check(&results, "q", PI * (1.0 - passing(1.0)), 1e-3);
    let results = solve(
        "[geometry]
        interval = 0, 1
        [domains]
        a = 0, 0.5
        b = 0.5, 1
        [mesh]
        divisions = 40
        [inner.s]
        directions = 16
        [equation.I]
        inner = s
        flux = sx*I
        [equation.I.a]
        source = -0.2*I
        [equation.I.b]
        source = -1.4*I
        [equation.I.x_min]
        value = 1/pi
        [results]
        q = at(1): integral_s(sx*I)",
    );
    check(&results, "q", passing(0.8), 1e-3);
}

/// Between gray walls, a medium in equilibrium with the radiation lets
/// `q/(1 + q*(2/e - 2))` pass if it is `q` between black ones.
#[test]
fn walls_reflect_radiation() {
    let passing = |emission: f64| {
        let results = solve(&line(
            40,
            &format!(
                "[parameters]
                e = {emission}
                s = 5.67e-8
                [material.m]
                conductivity = 1e-6
                [inner.w]
                directions = 8
                [equation.I]
                inner = w
                flux = wx*I
                source = s*T^4/pi - I
                [equation.I.x_min]
                value = e*s*1000^4/pi + (1 - e)/pi*integral_w(max(wx*nx, 0)*I)
                [equation.I.x_max]
                value = (1 - e)/pi*integral_w(max(wx*nx, 0)*I)
                [heat]
                initial = 700
                source = integral_w(I) - 4*s*T^4
                [results]
                q = at(1): integral_w(wx*I)/(s*1000^4)
                before = at(0): integral_w(wx*I)/(s*1000^4)"
            ),
        ));
        check(&results, "before", results[0].1, 1e-3);
        results[0].1
    };
    let [black, gray] = [passing(1.0), passing(0.5)];
    let expected = black / (1.0 + 2.0 * black);
    println!("{gray} instead of {expected}");
    assert!((gray / expected - 1.0).abs() < 1e-3);
}

/// Between walls as hot as the medium, radiation is the same everywhere and in all directions.
#[test]
fn radiation_in_equilibrium_is_uniform() {
    let results = solve(
        "[geometry]
        rectangle = 0, 0, 1, 1
        [mesh]
        divisions = 4, 4
        [inner.s]
        directions = 4
        [equation.I]
        inner = s
        flux = sx*I, sy*I
        source = mean_s(I) - I
        [equation.I.x_min]
        value = 1
        [equation.I.x_max]
        value = 1
        [equation.I.y_min]
        value = 1
        [equation.I.y_max]
        value = 1
        [results]
        low = min: mean_I
        high = max: mean_I
        q = max: abs(integral_s(sx*I))",
    );
    check(&results, "low", 1.0, 1e-6);
    check(&results, "high", 1.0, 1e-6);
    assert!(results[2].1 < 1e-6);
}

#[test]
fn formulas_need_a_place_along_the_coordinate() {
    let message = |rest: &str| {
        let text = line(
            2,
            &format!(
                "[inner.a]\nrange = 0, 1\n[equation.c]\ninner = a\ninner_flux = -c_a\nsource = 1 - c\n{rest}"
            ),
        );
        Simulation::new(&text, Path::new(""), &[])
            .err()
            .unwrap()
            .to_string()
    };
    assert!(message("[results]\nx = max: c").contains("mean_a(...)"));
    assert!(message("[equation.d]\nsource = a").contains("mean_a(...)"));
    assert!(message("[results]\nx = max: at_a(c, 2)").contains("inside the range"));
    assert!(message("[equation.c.a_max]\nfoo = 1").contains("value and inflow"));
}
