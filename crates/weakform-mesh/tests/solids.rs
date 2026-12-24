use std::f64::consts::PI;

use weakform_geometry::{Body, Face, Frame, Solid, Surface};
use weakform_mesh::{BoundaryId, BoundaryLayers, Mesh, MeshOptions, mesh_solid, quality};
use weakform_step::read_step;

const PLATE: &str = include_str!("../../weakform-step/tests/data/plate_with_hole.step");
const PIPE: &str = include_str!("../../weakform-step/tests/data/pipe.step");
const BRACKET: &str = include_str!("../../weakform-step/tests/data/bracket.step");
/// A hole that leaves only 0.5 mm of material to the side.
const LIGAMENT: &str = include_str!("../../weakform-step/tests/data/ligament.step");
/// A wedge with an angle of 10 degrees.
const WEDGE: &str = include_str!("../../weakform-step/tests/data/wedge.step");

/// A hexagon whose corners are cut by a cone, along hyperbolas.
const NUT: &str = include_str!("../../weakform-step/tests/data/chamfered_nut.step");
/// A round boss that touches the side of a rib along a line.
const TANGENT_BOSS: &str = include_str!("../../weakform-step/tests/data/tangent_boss.step");

const STACK: &str = include_str!("../../weakform-step/tests/data/stack.step");
const STACK_TILTED: &str = include_str!("../../weakform-step/tests/data/stack_tilted.step");
const PEGS: &str = include_str!("../../weakform-step/tests/data/pegs.step");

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
fn edges_can_be_hyperbolas() {
    // At each height, a disk with the radius of the cone without what extends beyond the
    // sides at a distance of 5 mm, or the whole hexagon where its corners are inside.
    let area = |height: f64| {
        let radius: f64 = 6.5 - height / 3.0;
        if radius > 10.0 / 3.0_f64.sqrt() {
            return 50.0 * 3.0_f64.sqrt();
        }
        let half = (5.0 / radius).min(1.0).acos();
        radius * radius * (PI - 6.0 * (half - half.sin() * half.cos()))
    };
    let step = 0.006;
    let heights = (0..1000).map(|i| (f64::from(i) + 0.5) * step);
    let exact: f64 = heights.map(|height| area(height) * step).sum();
    let errors = check(NUT, exact * 1e-9, &[1.5e-3], 0.7);
    assert!(errors[0] < 1e-3);
}

#[test]
fn faces_can_touch_tangentially() {
    // The space between both faces has an angle of zero, where cells cannot be good.
    let mesh = mesh(TANGENT_BOSS, 0.01);
    // The volume according to the program that wrote the file.
    assert!((volume(&mesh) / 209_914.36e-9 - 1.0).abs() < 1e-3);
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
    // Curved triangles approximate cylinders with an error of fourth order.
    let [coarse, fine] = [0.004, 0.002].map(|size| mesh(PIPE, size));
    for (name, radius) in [("face_1", 0.02), ("face_2", 0.01)] {
        let exact = 2.0 * PI * radius * 0.015;
        let [a, b] = [&coarse, &fine].map(|mesh| 1.0 - area(mesh, name) / exact);
        assert!(
            b.abs() < a.abs() / 6.0 && b.abs() < 1e-4,
            "{name}: {a:e} {b:e}"
        );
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
    assert!(errors[0] < 5e-4, "{name}: {errors:?}");
    // The order is 4, but errors of hollow and bulging faces partly cancel.
    assert!(errors[1] < errors[0] / 3.0, "{name}: {errors:?}");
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

fn domain_volume(mesh: &Mesh, name: &str) -> f64 {
    let domain = mesh.domain(name).unwrap();
    (0..mesh.cell_count())
        .filter(|&cell| mesh.cell_domain(cell) == domain)
        .map(|cell| mesh.cell_measure(cell))
        .sum()
}

#[test]
fn touching_bodies_share_their_contact() {
    // In millimeters: a plate with a block on it, a step over its side, a disc
    // half over its edge, and a pin through its hole.
    let disc = PI * 100.0;
    let pin = PI * 64.0;
    for (text, size) in [(STACK, 0.01), (STACK, 0.003), (STACK_TILTED, 0.005)] {
        let mesh = mesh(text, size);
        for (name, volume, tolerance) in [
            ("plate", (6000.0 - pin) * 10.0, 2e-3),
            ("block", 300.0 * 15.0, 1e-9),
            ("step", 600.0 * 5.0, 1e-9),
            ("pin", pin * 30.0, 4e-2),
            ("disc", disc * 4.0, 4e-2),
        ] {
            let error = domain_volume(&mesh, name) / (volume * 1e-9) - 1.0;
            assert!(error.abs() < tolerance, "{name}: {error:e}");
        }
        for (name, contact, tolerance) in [
            ("plate/block", 300.0, 1e-9),
            ("plate/step", 300.0, 1e-9),
            ("plate/disc", disc / 2.0, 4e-2),
            ("plate/pin", 2.0 * PI * 8.0 * 10.0, 1e-2),
            // The hole is filled, but the other faces of the plate remain.
            ("left", 600.0, 1e-9),
            ("face_7", 6000.0 - pin - 600.0 - disc / 2.0, 3e-3),
        ] {
            let error = area(&mesh, name) / (contact * 1e-6) - 1.0;
            assert!(error.abs() < tolerance, "{name}: {error:e}");
        }
        assert_eq!(area(&mesh, "face_5"), 0.0);
        assert!(mesh.boundary("block/step").is_none());
    }
}

#[test]
fn parts_of_an_assembly_are_in_place() {
    let mesh = mesh(PEGS, 0.004);
    let peg = PI * 25.0 * 20.0 * 1e-9;
    let mut centers = Vec::new();
    for name in ["peg_1", "peg_2"] {
        assert!((domain_volume(&mesh, name) / peg - 1.0).abs() < 0.03);
        let contact = area(&mesh, &format!("base_plate/{name}"));
        assert!((contact / (PI * 10.0 * 10.0 * 1e-6) - 1.0).abs() < 0.01);
        let domain = mesh.domain(name).unwrap();
        let mut center = [0.0; 3];
        for cell in (0..mesh.cell_count()).filter(|&c| mesh.cell_domain(c) == domain) {
            let weight = mesh.cell_measure(cell) / domain_volume(&mesh, name) / 4.0;
            for point in mesh.cell_points(cell) {
                (0..3).for_each(|i| center[i] += weight * point[i]);
            }
        }
        centers.push(center);
    }
    // The second one stands on its head.
    for (center, expected) in centers
        .iter()
        .zip([[0.025, 0.03, 0.01], [0.075, 0.03, 0.0]])
    {
        for i in 0..3 {
            assert!((center[i] - expected[i]).abs() < 1e-4, "{center:?}");
        }
    }
}

#[test]
fn ball_inside_of_a_shell() {
    let sphere = |name: &str, radius, axis| Face {
        name: name.to_owned(),
        surface: Surface::Sphere {
            frame: Frame::new([0.0; 3], axis, None).unwrap(),
            radius,
        },
        loops: Vec::new(),
        mesh_size: None,
    };
    let up = [0.0, 0.0, 1.0];
    let body = |name: &str, faces: &[usize]| Body {
        name: name.to_owned(),
        faces: faces.to_vec(),
    };
    let mut solid = Solid {
        faces: vec![
            sphere("outside", 2.0, up),
            sphere("cavity", 1.0, up),
            sphere("ball", 1.0, [1.0, 2.0, 0.5]),
        ],
        bodies: vec![body("shell", &[0, 1]), body("core", &[2])],
        ..Solid::default()
    };
    let options = MeshOptions::with_size(0.3);
    let mesh = mesh_solid(&solid, &options).unwrap();
    let ball = 4.0 / 3.0 * PI;
    assert!((domain_volume(&mesh, "core") / ball - 1.0).abs() < 0.04);
    assert!((domain_volume(&mesh, "shell") / (7.0 * ball) - 1.0).abs() < 0.02);
    assert!((area(&mesh, "shell/core") / (4.0 * PI) - 1.0).abs() < 0.03);

    // Refined cells have the same curved shape together.
    let cells: Vec<usize> = (0..mesh.cell_count()).step_by(7).collect();
    let refined = mesh.refined(&cells).mesh;
    assert!(refined.is_curved());
    for name in ["shell", "core"] {
        let [old, new] = [&mesh, &refined].map(|mesh| domain_volume(mesh, name));
        assert!((new / old - 1.0).abs() < 1e-12, "{new} {old}");
    }
    let [old, new] = [&mesh, &refined].map(|mesh| area(mesh, "shell/core"));
    assert!((new / old - 1.0).abs() < 1e-3, "{new} {old}");

    // Without the cavity both bodies fill the same space.
    solid.faces.remove(1);
    solid.bodies = vec![body("shell", &[0]), body("core", &[1])];
    assert!(mesh_solid(&solid, &options).is_err());
}

#[test]
fn layers_follow_curved_walls() {
    for name in ["ball", "elbow", "vase", "drilled", "wedge"] {
        let text = std::fs::read_to_string(format!(
            "{}/../weakform-step/tests/data/{name}.step",
            env!("CARGO_MANIFEST_DIR")
        ));
        let solid = read_step(text.unwrap().as_bytes()).unwrap();
        let mesh = mesh_solid(&solid, &MeshOptions::with_size(solid.diagonal() / 20.0)).unwrap();
        let height = solid.diagonal() / 1000.0;
        for count in [1, mesh.boundary_names().len()] {
            let layers = BoundaryLayers {
                boundaries: (0..count).map(BoundaryId).collect(),
                domains: Vec::new(),
                heights: vec![height, 1.5 * height, 2.0 * height, 3.0 * height],
            };
            let new = mesh.with_layers(&layers).unwrap();
            let change = volume(&new) / volume(&mesh) - 1.0;
            assert!(change.abs() < 1e-3, "{name}: {change:.1e}");
            for id in (0..mesh.boundary_names().len()).map(BoundaryId) {
                let change = new.boundary_measure(id) / mesh.boundary_measure(id) - 1.0;
                assert!(change.abs() < 1e-3, "{name}, {id:?}: {change:.1e}");
            }
        }
    }
}
