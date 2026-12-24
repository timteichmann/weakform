//! Parts with the details of real ones, built by `scripts/parts`.

use std::path::Path;

use weakform_model::Simulation;

fn solve(text: &str) -> Vec<(String, f64)> {
    let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/parts");
    let mut simulation = Simulation::new(text, &directory, &[]).unwrap_or_else(|e| panic!("{e}"));
    let (solutions, _) = simulation
        .run(None, |_| ())
        .unwrap_or_else(|e| panic!("{e}"));
    simulation.results(&solutions[0].state).unwrap()
}

fn check((name, value): &(String, f64), expected: f64, tolerance: f64) {
    println!("{name}: {value} instead of {expected}, limit {tolerance}");
    assert!(
        (value / expected - 1.0).abs() < tolerance,
        "{name}: {value} instead of {expected}"
    );
}

/// All heat from a source in the whole part leaves through one face, so that it tells the volume.
#[test]
fn volumes_agree_with_those_of_the_cad_kernel() {
    // The volumes of the program that made the parts, in m^3.
    let parts = [
        ("filter", "face_8", 2.533_409e-5),
        ("vessel", "face_20", 7.617_961e-3),
        ("mixer", "face_35", 8.991_359e-11),
    ];
    for (part, face, volume) in parts {
        let results = solve(&format!(
            "[geometry]\nstep = {part}.step\n[mesh]\naccuracy = coarse\n\
             [material.any]\nconductivity = 1\n[heat]\norder = 1\nsource = 1\n\
             [heat.{face}]\ntemperature = 0\n[results]\n{part} = reaction({face}): T"
        ));
        check(&results[0], -volume, 0.01);
    }
}

#[test]
fn a_flange_carries_the_pressure_in_a_vessel() {
    let results = solve(
        "[geometry]
         step = vessel.step
         [mesh]
         accuracy = normal
         [material.steel]
         like = steel
         [solid]
         order = 1
         [solid.face_20]
         fixed
         [solid.inside]
         boundaries = face_24, face_25, face_26, face_27, face_28
         pressure = 2e6
         [results]
         force = reaction(face_20): ux",
    );
    // The openings of both nozzles, of which one is tilted, do not carry any pressure.
    let straight = 0.052_f64.powi(2);
    let tilted = 0.029_f64.powi(2) / 35.0_f64.to_radians().cos();
    let force = 2e6 * std::f64::consts::PI * (straight - tilted);
    check(&results[0], force, 5e-3);
}
