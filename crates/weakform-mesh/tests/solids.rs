use std::f64::consts::PI;

use weakform_mesh::{Mesh, MeshOptions, mesh_solid, quality};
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
    (0..mesh.cell_count()).map(|c| mesh.cell_measure(c)).sum()
}

fn area(mesh: &Mesh, name: &str) -> f64 {
    mesh.boundary_measure(mesh.boundary(name).unwrap())
}

/// Checks the element quality for several sizes and returns the relative volume errors.
fn check(text: &str, exact: f64, sizes: &[f64], lowest_mean: f64) -> Vec<f64> {
    sizes
        .iter()
        .map(|&size| {
            let mesh = mesh(text, size);
            let qualities: Vec<f64> = (0..mesh.cell_count())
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

/// Volume and area of a body that a profile sweeps around an axis.
///
/// The profile is given by points `(r, z)` with the material to the left.
/// `bulges` adds the area between an arc and its chord with the distance of its
/// centroid from the axis.
fn swept_volume(points: &[[f64; 2]], bulges: &[[f64; 2]]) -> f64 {
    let mut moment = 0.0;
    for (i, a) in points.iter().enumerate() {
        let b = points[(i + 1) % points.len()];
        let cross = a[0] * b[1] - b[0] * a[1];
        moment += cross * (a[0] + b[0]) / 6.0;
    }
    moment += bulges.iter().map(|[area, r]| area * r).sum::<f64>();
    2.0 * PI * moment * 1e-9
}

/// Meshes a part from a file with two limits for the angle that an element spans.
///
/// The volume must converge to the exact one, and no element may be flat.
fn check_curved(name: &str, exact: f64, lowest_quality: f64) {
    let path = format!(
        "{}/../weakform-step/tests/data/{name}.step",
        env!("CARGO_MANIFEST_DIR")
    );
    let solid = read_step(&std::fs::read(path).unwrap()).unwrap();
    let errors = [0.4, 0.2].map(|max_angle| {
        let options = MeshOptions {
            max_angle,
            ..MeshOptions::with_size(solid.diagonal() / 3.0)
        };
        let mesh = mesh_solid(&solid, &options).unwrap();
        let worst = (0..mesh.cell_count())
            .map(|c| quality(mesh.cell_points(c)))
            .fold(f64::INFINITY, f64::min);
        let error = volume(&mesh) / exact - 1.0;
        println!(
            "{name}: {} cells, quality {worst:.3}, volume error {error:.2e}",
            mesh.cell_count()
        );
        assert!(worst > lowest_quality, "{name}: quality {worst}");
        error.abs()
    });
    assert!(errors[0] < 0.06, "{name}: {errors:?}");
    // The order is 2, but errors of hollow and bulging faces partly cancel.
    assert!(errors[1] < errors[0] / 2.2, "{name}: {errors:?}");
}

#[test]
fn spheres() {
    check_curved("ball", 4.0 / 3.0 * PI * 1e-6, 0.05);
    let cap = PI * 4.0 * (3.0 * 10.0 - 2.0) / 3.0;
    check_curved("capsule", 4.0 / 3.0 * PI * 1e-6 - cap * 1e-9, 0.05);
    check_curved("dome", 2.0 / 3.0 * PI * 1.728e-6, 0.05);
}

#[test]
fn tori() {
    let ring = 2.0 * PI * PI * 20.0 * 36.0 * 1e-9;
    check_curved("ring", ring, 0.05);
    check_curved("elbow", ring / 4.0, 0.05);
    check_curved("elbow_seam", ring / 4.0, 0.05);
    let block = PI * (400.0 - 25.0) * 30.0;
    // Half of a disc with its centroid at 4 r / (3 π) from the center.
    let groove = 2.0 * PI * (PI * 25.0 / 2.0) * (20.0 - 4.0 * 5.0 / (3.0 * PI));
    check_curved("grooved", (block - groove) * 1e-9, 0.05);
}

#[test]
fn cones() {
    check_curved("needle", PI * 16.0 * 30.0 / 3.0 * 1e-9, 0.02);
    let drilled = PI * (225.0 * 30.0 - 25.0 * 20.0 - 25.0 * 3.0 / 3.0) * 1e-9;
    check_curved("drilled", drilled, 0.05);
}

#[test]
fn parts_with_several_surfaces() {
    // The segment between a quarter arc of radius 1 and its chord, with the
    // distance of its centroid from both straight sides of the quarter.
    let segment: f64 = PI / 4.0 - 0.5;
    let centroid = (1.0 / 3.0 - 1.0 / 6.0) / segment;
    let button = swept_volume(
        &[
            [0.0, 0.0],
            [12.0, 4.0],
            [12.0, 6.0],
            [8.0, 10.0],
            [0.0, 10.0],
        ],
        &[[16.0 * segment, 8.0 + 4.0 * centroid]],
    );
    check_curved("button", button, 0.05);
    let shaft = swept_volume(
        &[
            [0.0, 0.0],
            [20.0, 0.0],
            [22.0, 2.0],
            [22.0, 8.0],
            [12.0, 8.0],
            [8.0, 12.0],
            [8.0, 40.0],
            [0.0, 48.0],
        ],
        &[
            // The fillet is hollow, the ball end is not.
            [-16.0 * segment, 12.0 - 4.0 * centroid],
            [64.0 * segment, 8.0 * centroid],
        ],
    );
    check_curved("shaft", shaft, 0.05);
    // The same with splines instead of the cone, the torus and the sphere.
    check_curved("spline_shaft", shaft, 0.05);
}

#[test]
fn splines_and_swept_curves() {
    // Volumes from integration of the curves and control points.
    check_curved("wave", 14403.077220598045e-9, 0.05);
    check_curved("vase", 12608.37819e-9, 0.05);
    check_curved("cam", 4645.76097e-9, 0.05);
}
