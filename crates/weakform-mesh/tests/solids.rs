use std::f64::consts::PI;

use weakform_mesh::{Mesh, MeshOptions, mesh_solid, quality, signed_volume};
use weakform_step::read_step;

const PLATE: &str = include_str!("../../weakform-step/tests/data/plate_with_hole.step");
const PIPE: &str = include_str!("../../weakform-step/tests/data/pipe.step");
const BRACKET: &str = include_str!("../../weakform-step/tests/data/bracket.step");
/// A hole that leaves only 0.5 mm of material to the side.
const LIGAMENT: &str = include_str!("../../weakform-step/tests/data/ligament.step");
/// A wedge with an angle of 10 degrees.
const WEDGE: &str = include_str!("../../weakform-step/tests/data/wedge.step");

fn mesh(text: &str, size: f64) -> Mesh {
    let solid = read_step(text.as_bytes()).unwrap();
    mesh_solid(&solid, &MeshOptions::with_size(size)).unwrap()
}

fn volume(mesh: &Mesh) -> f64 {
    (0..mesh.cells().len())
        .map(|c| signed_volume(mesh.cell_points(c)))
        .sum()
}

fn area(mesh: &Mesh, name: &str) -> f64 {
    mesh.boundary_area(mesh.boundary(name).unwrap())
}

/// Checks the element quality for several sizes and returns the relative volume errors.
fn check(text: &str, exact: f64, sizes: &[f64], lowest_mean: f64) -> Vec<f64> {
    sizes
        .iter()
        .map(|&size| {
            let mesh = mesh(text, size);
            let qualities: Vec<f64> = (0..mesh.cells().len())
                .map(|c| quality(mesh.cell_points(c)))
                .collect();
            let worst = qualities.iter().copied().fold(f64::INFINITY, f64::min);
            let mean = qualities.iter().sum::<f64>() / qualities.len() as f64;
            let error = (volume(&mesh) / exact - 1.0).abs();
            println!(
                "size {size}: {} cells, {} vertices, quality {worst:.3} (mean {mean:.3}), volume error {error:.2e}",
                qualities.len(),
                mesh.vertices().len()
            );
            assert!(worst > 0.05 && mean > lowest_mean, "worst {worst}, mean {mean}");
            error
        })
        .collect()
}

#[test]
fn plate_with_hole() {
    let exact = (100.0 * 60.0 - PI * 100.0) * 10.0 * 1e-9;
    let errors = check(PLATE, exact, &[0.02, 0.01, 0.005], 0.7);
    assert!(errors.iter().all(|&error| error < 2e-3));
    let mesh = mesh(PLATE, 0.01);
    assert!((area(&mesh, "right") / 6e-4 - 1.0).abs() < 1e-12);
    assert!((area(&mesh, "face_5") / (2.0 * PI * 1e-4) - 1.0).abs() < 1e-2);
}

#[test]
fn pipe_without_seams() {
    let exact = PI * (400.0 - 100.0) * 15.0 * 1e-9;
    check(PIPE, exact, &[0.01, 0.004], 0.7);
    // Flat triangles approximate cylinders with an error of second order.
    let [coarse, fine] = [0.004, 0.002].map(|size| mesh(PIPE, size));
    for (name, radius) in [("face_1", 0.02), ("face_2", 0.01)] {
        let exact = 2.0 * PI * radius * 0.015;
        let [a, b] = [&coarse, &fine].map(|mesh| 1.0 - area(mesh, name) / exact);
        assert!(b > 0.0 && b < a / 2.5 && b < 0.01, "{name}: {a:e} {b:e}");
    }
}

#[test]
fn tilted_concave_bracket_in_inches() {
    let exact = (4.0 + 2.0 - 2.0 * PI * 0.0625) * 0.0254_f64.powi(3);
    let errors = check(BRACKET, exact, &[0.02, 0.01, 0.005], 0.7);
    assert!(errors.iter().all(|&error| error < 5e-3));
}

#[test]
fn thin_and_sharp_parts() {
    let exact = (40.0 * 40.0 - PI * 100.0) * 5.0 * 1e-9;
    let errors = check(LIGAMENT, exact, &[0.03, 0.004], 0.6);
    assert!(errors.iter().all(|&error| error < 1e-2));
    let exact = 0.5 * 50.0 * 8.68 * 10.0 * 1e-9;
    // Elements that fill a sharp edge are necessarily slim.
    let errors = check(WEDGE, exact, &[0.03, 0.004], 0.45);
    assert!(errors.iter().all(|&error| error < 1e-9));
}
