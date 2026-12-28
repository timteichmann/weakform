//! Unions, differences and intersections, checked by the volumes of their meshes.

use std::f64::consts::{PI, SQRT_2};

use weakform_geometry::{Frame, Solid};
use weakform_mesh::{
    BoundaryId, BoundaryLayers, Mesh, MeshOptions, mesh_periodic_solid, mesh_solid, quality,
};
use weakform_solids::*;
use weakform_step::read_step;

fn mesh(solid: &Solid, size: f64) -> Mesh {
    let mesh = mesh_solid(solid, &MeshOptions::with_size(size)).unwrap();
    let worst = (0..mesh.cell_count())
        .map(|c| quality(mesh.cell_points(c)))
        .fold(f64::INFINITY, f64::min);
    println!("{} cells, worst quality {worst:.3}", mesh.cell_count());
    mesh
}

fn volume(mesh: &Mesh) -> f64 {
    (0..mesh.cell_count()).map(|c| mesh.cell_measure(c)).sum()
}

fn domain_volume(mesh: &Mesh, name: &str) -> f64 {
    let domain = mesh.domain(name).unwrap();
    let cells = (0..mesh.cell_count()).filter(|&c| mesh.cell_domain(c) == domain);
    cells.map(|c| mesh.cell_measure(c)).sum()
}

fn assert_close(value: f64, exact: f64, tolerance: f64) {
    println!("{value:.6} instead of {exact:.6}");
    assert!((value / exact - 1.0).abs() < tolerance);
}

fn cube() -> Solid {
    block("cube", [-1.0; 3], [1.0; 3]).unwrap()
}

/// A cylinder of some radius along an axis through the origin.
fn rod(name: &str, axis: usize, radius: f64, length: f64) -> Solid {
    let (mut base, mut along) = ([0.0; 3], [0.0; 3]);
    base[axis] = -length / 2.0;
    along[axis] = length;
    cylinder(name, base, along, radius).unwrap()
}

#[test]
fn holes_and_cavities() {
    let hole = rod("hole", 2, 0.5, 3.0);
    let drilled = difference("part", &[&cube(), &hole]).unwrap();
    assert_eq!(drilled.faces.len(), 7);
    let mesh_drilled = mesh(&drilled, 0.4);
    assert_close(volume(&mesh_drilled), 8.0 - 0.5 * PI, 1e-3);
    let side = mesh_drilled.boundary("hole_side").unwrap();
    assert_close(mesh_drilled.boundary_measure(side), 2.0 * PI, 1e-3);
    // The ball does not touch the boundary.
    let ball = sphere("ball", [0.1, 0.0, 0.0], 0.6).unwrap();
    let hollow = difference("part", &[&cube(), &ball]).unwrap();
    let exact = 8.0 - 4.0 / 3.0 * PI * 0.6_f64.powi(3);
    assert_close(volume(&mesh(&hollow, 0.4)), exact, 1e-3);
    // A tool that reaches a corner, and one that ends inside.
    let ball = sphere("ball", [1.0; 3], 0.8).unwrap();
    let bitten = difference("part", &[&cube(), &ball]).unwrap();
    let exact = 8.0 - PI / 6.0 * 0.8_f64.powi(3);
    assert_close(volume(&mesh(&bitten, 0.3)), exact, 1e-3);
    let pocket = cylinder("pocket", [0.0; 3], [0.0, 0.0, 2.0], 0.4).unwrap();
    let blind = difference("part", &[&cube(), &pocket]).unwrap();
    assert_close(volume(&mesh(&blind, 0.3)), 8.0 - 0.16 * PI, 1e-3);
}

/// Small holes and dimples in a plate that is much larger.
#[test]
fn small_details_of_large_faces() {
    for length in [20.0, 300.0] {
        let plate = block("plate", [0.0; 3], [length, length, 10.0]).unwrap();
        let place = |height: f64| [0.31 * length, 0.57 * length, height];
        let hole = cylinder("hole", place(-1.0), [0.0, 0.0, 12.0], 0.5).unwrap();
        // The widest part of the ball is above the plate.
        let ball = sphere("ball", place(10.1), 0.5).unwrap();
        let ring = torus("ring", place(10.1), [0.1, 0.0, 1.0], 1.0, 0.3).unwrap();
        for (tool, faces) in [(hole, 7), (ball, 7), (ring, 8)] {
            let part = difference("part", &[&plate, &tool]).unwrap();
            assert_eq!(part.faces.len(), faces, "{}", tool.bodies[0].name);
        }
    }
}

#[test]
fn parts_without_a_volume_tell_how_thick_they_must_be() {
    let below = block("below", [0.0; 3], [1.0; 3]).unwrap();
    let film = block("film", [0.0, 0.0, 1.0], [1.0, 1.0, 1.000_001]).unwrap();
    let message = together(&[&below, &film]).unwrap_err();
    assert!(
        message.contains("\"film\"") && message.contains("thinner than 5.7e-6 m"),
        "{message}"
    );
}

/// A film that is thinner than the distance at which points are the same.
#[test]
fn vanishing_films_are_an_error() {
    let block_below = block("block", [0.0; 3], [1.0, 0.2, 0.2]).unwrap();
    let film = |height: f64| {
        let film = block("film", [0.0, 0.0, 0.2], [2e-3, 2e-3, 0.2 + height]).unwrap();
        let both = together(&[&block_below, &film]).unwrap();
        mesh_solid(&both, &MeshOptions::with_size(0.2))
    };
    assert!(film(5e-7).is_err());
}

#[test]
fn round_shapes() {
    let balls = [0.0, 1.0].map(|x| sphere("ball", [x, 0.0, 0.0], 1.0).unwrap());
    let lens = intersection("lens", &[&balls[0], &balls[1]]).unwrap();
    assert_close(volume(&mesh(&lens, 0.3)), 5.0 * PI / 12.0, 1e-3);
    // Two ellipses cross at the points where the surfaces are parallel.
    let rods = [0, 1].map(|axis| rod("rod", axis, 0.5, 3.0));
    let common = intersection("common", &[&rods[0], &rods[1]]).unwrap();
    assert_close(volume(&mesh(&common, 0.2)), 16.0 / 3.0 * 0.125, 1e-3);
    let cross = union("cross", &[&rods[0], &rods[1]]).unwrap();
    assert_close(volume(&mesh(&cross, 0.3)), 1.5 * PI - 2.0 / 3.0, 1e-3);
    // The curve between different radii is neither a line nor an ellipse.
    let (small, large) = (rod("small", 0, 0.3, 3.0), rod("large", 1, 0.5, 3.0));
    let steps = 100_000;
    let shared = (0..steps).map(|i| {
        let x = 0.3 * (f64::from(i) + 0.5) / f64::from(steps);
        8.0 * ((0.09 - x * x) * (0.25 - x * x)).sqrt() * 0.3 / f64::from(steps)
    });
    let shared: f64 = shared.sum();
    let tee = union("tee", &[&small, &large]).unwrap();
    let exact = 3.0 * PI * (0.09 + 0.25) - shared;
    assert_close(volume(&mesh(&tee, 0.25)), exact, 1e-3);
    let ring = torus("ring", [0.0; 3], [0.0, 0.0, 1.0], 1.0, 0.3).unwrap();
    let half = block("half", [0.0, -2.0, -2.0], [2.0; 3]).unwrap();
    let bow = intersection("bow", &[&ring, &half]).unwrap();
    assert_close(volume(&mesh(&bow, 0.3)), PI * PI * 0.09, 1e-3);
    // Half of the tube is cut off all around.
    let below = block("below", [-2.0; 3], [2.0, 2.0, 0.0]).unwrap();
    let gutter = difference("gutter", &[&ring, &below]).unwrap();
    assert_close(volume(&mesh(&gutter, 0.3)), PI * PI * 0.09, 1e-3);
    let tip = cone("tip", [0.0; 3], [0.0, 0.0, 2.0], [1.0, 0.0]).unwrap();
    let hole = rod("hole", 0, 0.25, 3.0);
    let cap = block("cap", [-2.0, -2.0, 1.0], [2.0, 2.0, 3.0]).unwrap();
    let needle = intersection("needle", &[&tip, &cap]).unwrap();
    assert_close(volume(&mesh(&needle, 0.2)), PI / 12.0, 1e-3);
    // Planes at an angle of 60 degrees meet on the axis.
    let side = block("side", [-3.0, 0.0, -1.0], [3.0; 3]).unwrap();
    let turn = Frame::rotation([0.0, 0.0, 1.0], 2.0 * PI / 3.0).unwrap();
    let slice = intersection("slice", &[&tip, &side, &side.placed(&turn)]).unwrap();
    assert_close(volume(&mesh(&slice, 0.2)), PI / 9.0, 1e-3);
    // The loop around the notch runs through the tip.
    let spike = cone(
        "spike",
        [0.0, 0.0, 0.00025],
        [0.0, 0.00075, 0.0],
        [0.0005, 0.0],
    )
    .unwrap();
    let notch = block("notch", [0.0, 0.0005, -0.0005], [0.00075, 0.0015, 0.0005]).unwrap();
    let notched = difference("notched", &[&spike, &notch]).unwrap();
    let exact = 53.0 * PI / 864.0 * 1e-9;
    assert_close(volume(&mesh(&notched, 0.0004)), exact, 1e-3);
    // The groove touches the plane through the middle of the ball.
    let ball = sphere("ball", [0.0; 3], 0.75).unwrap();
    let groove = cylinder("groove", [0.5, -1.0, -0.75], [0.0, 2.0, 0.0], 0.75).unwrap();
    let rest = difference("rest", &[&ball, &groove]).unwrap();
    let shared = intersection("shared", &[&ball, &groove]).unwrap();
    let sum = volume(&mesh(&rest, 0.2)) + volume(&mesh(&shared, 0.2));
    assert_close(sum, 0.5625 * PI, 1e-3);
    // The bottom of the post touches the bar along a line through its middle.
    let post = cylinder("post", [0.0, 0.0, -0.75], [0.0, 0.0, 1.75], 0.5).unwrap();
    let bar = cylinder("bar", [0.0; 3], [2.0, 0.0, 0.0], 0.75).unwrap();
    let both = union("both", &[&post, &bar]).unwrap();
    let shared = intersection("shared", &[&post, &bar]).unwrap();
    let sum = volume(&mesh(&both, 0.3)) + volume(&mesh(&shared, 0.2));
    assert_close(sum, 1.5625 * PI, 1e-3);
    let drilled = difference("drilled", &[&tip, &hole]).unwrap();
    let rest = intersection("rest", &[&tip, &hole]).unwrap();
    let sum = volume(&mesh(&drilled, 0.25)) + volume(&mesh(&rest, 0.15));
    assert_close(sum, 2.0 * PI / 3.0, 1e-3);
    // An edge and a face of the block meet on the circle at the bottom.
    let stump = cone("stump", [0.0; 3], [0.0, 0.0, 1.5], [0.75, 0.25]).unwrap();
    let corner = block("corner", [-0.25, 0.0, 0.0], [0.75, 1.0, 0.75]).unwrap();
    let rest = difference("rest", &[&stump, &corner]).unwrap();
    let shared = intersection("shared", &[&stump, &corner]).unwrap();
    let sum = volume(&mesh(&rest, 0.2)) + volume(&mesh(&shared, 0.2));
    assert_close(sum, 0.40625 * PI, 1e-3);
}

/// Surfaces that touch along circles and at points, without crossing.
#[test]
fn tangent_surfaces() {
    // The end of the rod is as far from its middle as the ball reaches.
    let rod = cylinder("rod", [0.0; 3], [0.0, 0.0, 1.0], 1.0).unwrap();
    let ball = sphere("ball", [0.0; 3], 1.0).unwrap();
    let half = 2.0 / 3.0 * PI;
    let domed = union("part", &[&rod, &ball]).unwrap();
    assert_close(volume(&mesh(&domed, 0.5)), PI + half, 2e-3);
    let common = intersection("part", &[&rod, &ball]).unwrap();
    assert_close(volume(&mesh(&common, 0.5)), half, 2e-3);
    let rest = difference("part", &[&ball, &rod]).unwrap();
    assert_close(volume(&mesh(&rest, 0.5)), half, 2e-3);
    // A ring that touches the rod from inside.
    let ring = torus("ring", [0.0, 0.0, 0.5], [0.0, 0.0, 1.0], 0.75, 0.25).unwrap();
    let whole = union("part", &[&rod, &ring]).unwrap();
    assert_close(volume(&mesh(&whole, 0.5)), PI, 2e-3);
    let inner = intersection("part", &[&rod, &ring]).unwrap();
    let exact = 2.0 * PI * PI * 0.75 * 0.25 * 0.25;
    assert_close(volume(&mesh(&inner, 0.3)), exact, 5e-3);
}

/// A rounded corner that ends in the plane in which the air around it ends as well.
#[test]
fn rounded_corners_end_in_a_plane() {
    let slab = block("slab", [0.0, -2.0, 0.0], [2.0, 1.0, 1.0]).unwrap();
    let wide = block("wide", [-1.0, -2.0, 0.0], [2.0, 0.0, 1.0]).unwrap();
    let corner = cylinder("corner", [0.0; 3], [0.0, 0.0, 1.0], 1.0).unwrap();
    let part = union("part", &[&slab, &wide, &corner]).unwrap();
    let air = block("air", [-5.0, -5.0, 0.0], [5.0; 3]).unwrap();
    let scene = mesh(&together(&[&part, &air]).unwrap(), 0.5);
    assert_close(domain_volume(&scene, "part"), 8.0 + PI / 4.0, 2e-3);
    let worst = (0..scene.cell_count()).map(|c| quality(scene.cell_points(c)));
    assert!(worst.fold(1.0, f64::min) > 0.1);
}

/// Cones that keep their tip, although something else cuts into their side.
#[test]
fn cones_with_openings() {
    let long = cone("peak", [0.5, -0.5, 0.0], [0.0, 2.0, 0.0], [1.0, 0.0]).unwrap();
    let short = cone("peak", [0.0, 0.0, -0.5], [0.0, -1.0, 0.0], [1.0, 0.0]).unwrap();
    // A box whose corner reaches into the side, and a ball that leaves narrow corners.
    let slab = block("other", [1.0, 0.0, 0.5], [3.0, 0.5, 1.5]).unwrap();
    let ball = sphere("other", [0.5, 0.0, -0.5], 1.0).unwrap();
    for (peak, other, exact) in [
        (&long, &slab, 2.0 / 3.0 * PI + 1.0),
        (&short, &ball, 5.0 / 3.0 * PI),
    ] {
        let whole = union("part", &[peak, other]).unwrap();
        let common = intersection("part", &[peak, other]).unwrap();
        // The union is put into air, for which its faces are examined again.
        let air = block("air", [-4.0; 3], [4.0; 3]).unwrap();
        let scene = mesh(&together(&[&whole, &air]).unwrap(), 0.4);
        let sum = domain_volume(&scene, "part") + volume(&mesh(&common, 0.2));
        assert_close(sum, exact, 4e-3);
    }
}

/// A cone whose rim is cut off by a very short edge next to long ones.
#[test]
fn short_edges_next_to_long_ones() {
    let peak = cone(
        "a",
        [0.14, 0.672, 0.578],
        [0.1598, 0.2618, 1.271],
        [0.745, 0.0],
    )
    .unwrap();
    let post = cylinder("b", [-0.243, 0.346, 0.403], [1.0098, 0.2244, -0.71], 0.615).unwrap();
    let whole = union("part", &[&peak, &post]).unwrap();
    let common = intersection("part", &[&peak, &post]).unwrap();
    let air = block("air", [-3.0; 3], [3.0; 3]).unwrap();
    let sum = [whole, common].map(|part| {
        let scene = together(&[&part, &air]).unwrap();
        domain_volume(&mesh(&scene, 0.4), "part")
    });
    let square = |[x, y, z]: [f64; 3]| x * x + y * y + z * z;
    let cone_volume = PI / 3.0 * 0.745 * 0.745 * square([0.1598, 0.2618, 1.271]).sqrt();
    let post_volume = PI * 0.615 * 0.615 * square([1.0098, 0.2244, -0.71]).sqrt();
    assert_close(sum[0] + sum[1], cone_volume + post_volume, 4e-3);
}

/// Surfaces that touch where the curves in which they intersect cross.
#[test]
fn tangent_surfaces_that_cross() {
    let common = |a: &Solid, b: &Solid| intersection("part", &[a, b]).unwrap();
    // Two equal cylinders.
    let (first, second) = (rod("a", 0, 0.5, 3.0), rod("b", 2, 0.5, 3.0));
    let both = common(&first, &second);
    assert_close(volume(&mesh(&both, 0.3)), 2.0 / 3.0, 2e-3);
    // The body of Viviani, a ball in a cylinder that touches it and its middle.
    let ball = sphere("ball", [0.0; 3], 1.0).unwrap();
    let post = cylinder("post", [0.5, 0.0, -2.0], [0.0, 0.0, 4.0], 0.5).unwrap();
    let exact = 2.0 / 3.0 * PI - 8.0 / 9.0;
    assert_close(volume(&mesh(&common(&ball, &post), 0.3)), exact, 2e-3);
    // Others without a simple formula: a cylinder that touches a larger one from inside, two
    // cones that touch, and a box whose edges end on the ball at the height of its middle.
    let small = cylinder("a", [0.0, -1.0, -0.5], [0.0, 2.0, 0.0], 0.5).unwrap();
    let large = cylinder("b", [-0.5, 0.5, -1.0], [2.0, 0.0, 0.0], 1.0).unwrap();
    let tip = cone("a", [0.0, 1.0, -0.5], [0.0, -1.0, 0.0], [1.0, 0.0]).unwrap();
    let stub = cone("b", [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [0.5, 0.25]).unwrap();
    let corner = block("b", [-0.5, -0.5, -0.5], [1.5, 1.5, 0.0]).unwrap();
    let cone_volumes = PI / 3.0 + 7.0 / 48.0 * PI;
    for (a, b, exact) in [
        (&small, &large, 2.5 * PI),
        (&tip, &stub, cone_volumes),
        (&ball, &corner, 4.0 / 3.0 * PI + 2.0),
    ] {
        let whole = union("part", &[a, b]).unwrap();
        let sum = [whole, common(a, b)].map(|solid| volume(&mesh(&solid, 0.3)));
        assert_close(sum[0] + sum[1], exact, 2e-3);
    }
}

#[test]
fn touching_bodies_share_their_faces() {
    let base = block("base", [0.0; 3], [2.0, 2.0, 1.0]).unwrap();
    let post = cylinder("post", [1.0, 1.0, 1.0], [0.0, 0.0, 1.0], 0.5).unwrap();
    let air = block("air", [-1.0, -1.0, 0.0], [3.0; 3]).unwrap();
    // The base lies on the bottom of the air.
    let scene = together(&[&base, &post, &air]).unwrap();
    let mesh_scene = mesh(&scene, 0.5);
    let post_volume = PI / 4.0;
    assert_close(domain_volume(&mesh_scene, "base"), 4.0, 1e-9);
    assert_close(domain_volume(&mesh_scene, "post"), post_volume, 2e-3);
    let rest = 48.0 - 4.0 - post_volume;
    assert_close(domain_volume(&mesh_scene, "air"), rest, 1e-3);
    for (name, area) in [("base/post", post_volume), ("post/air", 1.25 * PI)] {
        let boundary = mesh_scene.boundary(name).unwrap();
        assert_close(mesh_scene.boundary_measure(boundary), area, 2e-3);
    }
    let whole = union("whole", &[&base, &post]).unwrap();
    assert_close(volume(&mesh(&whole, 0.4)), 4.0 + post_volume, 1e-3);
    let apart = block("apart", [5.0; 3], [6.0; 3]).unwrap();
    assert!(intersection("none", &[&base, &apart]).is_err());
}

#[test]
fn turned_bodies() {
    let turn = |axis, angle| Frame::rotation(axis, angle).unwrap();
    // A square turned by an eighth leaves an octagon.
    let turned = cube().placed(&turn([0.0, 0.0, 1.0], PI / 4.0));
    let octagon = intersection("octagon", &[&cube(), &turned]).unwrap();
    assert_close(volume(&mesh(&octagon, 0.5)), 16.0 * (SQRT_2 - 1.0), 1e-9);
    let ring = torus("ring", [0.3, 0.1, 0.0], [0.2, 0.1, 1.0], 0.9, 0.35).unwrap();
    let peak = cone("peak", [-0.2, 0.1, -1.2], [0.1, 0.0, 2.6], [1.1, 0.2]).unwrap();
    let shapes = [
        cube(),
        rod("rod", 0, 0.45, 2.7),
        sphere("ball", [0.3, 0.2, 0.1], 1.05).unwrap(),
        ring,
        peak,
    ];
    let measure = |solid: Result<Solid, String>| {
        let mesh = mesh_solid(&solid?, &MeshOptions::with_size(0.4));
        mesh.map(|mesh| volume(&mesh)).map_err(|e| e.to_string())
    };
    let volumes = shapes
        .each_ref()
        .map(|shape| measure(Ok(shape.clone())).unwrap());
    let mut angle = 0.4;
    std::thread::scope(|scope| {
        for (i, a) in shapes.iter().enumerate() {
            for (j, b) in shapes[..i].iter().enumerate() {
                angle += 0.83;
                let b = b.placed(&turn([0.3, -0.7, 0.5], angle));
                scope.spawn(move || {
                    let measure = |solid| measure(solid).unwrap_or_else(|e| panic!("{i} {j}: {e}"));
                    let common = measure(intersection("common", &[a, &b]));
                    let all = measure(union("all", &[a, &b]));
                    let first = measure(difference("first", &[a, &b]));
                    let second = measure(difference("second", &[&b, a]));
                    let (whole, other) = (volumes[i], volumes[j]);
                    println!("{i} {j}: {common:.5} {all:.5} {first:.5} {second:.5}");
                    assert!((common + first - whole).abs() < 3e-3 * whole);
                    assert!((common + second - other).abs() < 3e-3 * other);
                    assert!((common + first + second - all).abs() < 3e-3 * all);
                });
            }
        }
    });
}

/// Every part of the import tests in a box of air.
#[test]
fn imported_parts_in_air() {
    let directory = concat!(env!("CARGO_MANIFEST_DIR"), "/../weakform-step/tests/data");
    let mut paths: Vec<_> = std::fs::read_dir(directory)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| path.extension().is_some_and(|e| e == "step"))
        .collect();
    paths.sort();
    let run = |path: &std::path::PathBuf, cuts: &[f64]| -> Result<(), String> {
        let part = read_step(&std::fs::read(path).unwrap()).map_err(|e| e.to_string())?;
        let size = part.diagonal();
        let alone = mesh_solid(&part, &MeshOptions::with_size(size / 8.0))
            .map_err(|e| format!("alone: {e}"))?;
        let vertices = alone.vertices();
        let limit = |start: f64, choose: fn(f64, f64) -> f64, margin: f64| {
            let mut corner = [0, 1, 2].map(|i| vertices.iter().map(|v| v[i]).fold(start, choose));
            corner.iter_mut().for_each(|x| *x += margin * size);
            corner
        };
        let low = limit(f64::INFINITY, f64::min, -0.2);
        let high = limit(f64::NEG_INFINITY, f64::max, 0.2);
        // Where the box is cut, it ends inside of the part.
        for &cut in cuts {
            let mut low = low;
            low[0] += cut * (high[0] - low[0]);
            let air = block("air", low, high).ok_or("no box")?;
            let whole = block("air", low, high).ok_or("no box")?;
            let scene = together(&[&part, &air]).map_err(|e| format!("cut {cut}: {e}"))?;
            let options = MeshOptions::with_size(size / 5.0);
            let mesh = mesh_solid(&scene, &options).map_err(|e| format!("cut {cut}: {e}"))?;
            let inside = if cut == 0.0 {
                volume(&alone)
            } else {
                let inside = intersection("inside", &[&part, &whole]);
                let inside = inside.map_err(|e| format!("inside {cut}: {e}"))?;
                let inside = mesh_solid(&inside, &options);
                volume(&inside.map_err(|e| format!("inside {cut}: {e}"))?)
            };
            let sizes: Vec<f64> = (0..3).map(|i| high[i] - low[i]).collect();
            let exact = sizes[0] * sizes[1] * sizes[2] - inside;
            let air = domain_volume(&mesh, "air");
            if (air / exact - 1.0).abs() > 2e-3 {
                return Err(format!("cut {cut}: air {air:e} instead of {exact:e}"));
            }
            let part = volume(&mesh) - air;
            if (part / volume(&alone) - 1.0).abs() > 5e-3 {
                return Err(format!("cut {cut}: part {part:e}"));
            }
        }
        Ok(())
    };
    let next = std::sync::atomic::AtomicUsize::new(0);
    let failures = std::sync::Mutex::new(Vec::new());
    std::thread::scope(|scope| {
        for _ in 0..6 {
            scope.spawn(|| {
                loop {
                    let index = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    let Some(path) = paths.get(index) else { break };
                    let start = std::time::Instant::now();
                    // A box around the whole part crosses none of its faces, which some show.
                    let cuts: &[f64] = if index.is_multiple_of(3) {
                        &[0.0, 0.45]
                    } else {
                        &[0.45]
                    };
                    let result = run(path, cuts);
                    let name = path.file_name().unwrap().to_string_lossy();
                    println!("{name}: {:.1?} {result:?}", start.elapsed());
                    if let Err(error) = result {
                        failures.lock().unwrap().push(format!("{name}: {error}"));
                    }
                }
            });
        }
    });
    let failures = failures.into_inner().unwrap();
    assert!(failures.is_empty(), "{failures:#?}");
}

/// Meshes a solid that repeats itself between pairs of boundaries, with layers at walls.
fn assert_repeats(solid: &Solid, pairs: &[[&str; 2]], size: f64, wall: Option<&str>) {
    let names: Vec<[String; 2]> = pairs.iter().map(|pair| pair.map(str::to_owned)).collect();
    let mut mesh = mesh_periodic_solid(solid, &names, &MeshOptions::with_size(size)).unwrap();
    let pairs: Vec<[BoundaryId; 2]> = pairs
        .iter()
        .map(|pair| pair.map(|name| mesh.boundary(name).unwrap()))
        .collect();
    mesh.connect(&pairs);
    if let Some(wall) = wall {
        let layers = BoundaryLayers {
            boundaries: vec![mesh.boundary(wall).unwrap()],
            domains: Vec::new(),
            heights: vec![0.02, 0.03],
        };
        mesh = mesh.with_layers(&layers).unwrap();
    }
    println!("{} cells", mesh.cell_count());
    for pair in pairs {
        let names = pair.map(|id| &mesh.boundary_names()[id.0]);
        assert!(mesh.is_connected(pair), "{names:?}");
    }
    // Curved sides continue as well.
    let bend = |edge: usize| -> [f64; 3] {
        let start = mesh.vertices()[mesh.edges()[edge][0]];
        let middle = mesh.edge_middle(edge);
        std::array::from_fn(|i| middle[i] - start[i])
    };
    for (edge, class) in mesh.edge_classes().into_iter().enumerate() {
        let (own, other) = (bend(edge), bend(class));
        assert!((0..3).all(|i| (own[i] - other[i]).abs() < 1e-9));
    }
}

#[test]
fn opposite_sides_get_the_same_triangles() {
    let sides = [
        ["cube_x_min", "cube_x_max"],
        ["cube_y_min", "cube_y_max"],
        ["cube_z_min", "cube_z_max"],
    ];
    // Rods in all directions that cross in an open cell, whose edges begin anywhere.
    let rods = [0, 1, 2].map(|axis| rod("rod", axis, 0.5, 3.0));
    let foam = difference("part", &[&cube(), &rods[0], &rods[1], &rods[2]]).unwrap();
    assert_repeats(&foam, &sides, 0.4, None);
    assert_repeats(&foam, &sides, 0.4, Some("rod_side"));

    // Grains of another material that continue on the other side.
    let grains = [-0.9, 1.1].map(|x| sphere("grain", [x, 0.2, 0.3], 0.5).unwrap());
    let both = union("grains", &[&grains[0], &grains[1]]).unwrap();
    let inside = block("cut", [-1.0; 3], [1.0; 3]).unwrap();
    let inside = intersection("grains", &[&inside, &both]).unwrap();
    let mixture = together(&[&inside, &cube()]).unwrap();
    let mut all = sides.to_vec();
    all.push(["cut_x_min", "cut_x_max"]);
    assert_repeats(&mixture, &all, 0.5, None);

    // A curved tile whose sides fit into each other, turned into any direction.
    let bumps = [("left", -1.8), ("right", -0.8)].map(|(name, x)| {
        let bump = cylinder(name, [x, 0.0, -2.0], [0.0, 0.0, 4.0], 1.5).unwrap();
        (name, bump)
    });
    let [(_, left), (_, right)] = &bumps;
    let tile = intersection("tile", &[&cube(), right]).unwrap();
    let tile = difference("tile", &[&tile, left]).unwrap();
    let turned = tile.placed(&Frame::rotation([0.3, 1.0, 0.2], 0.7).unwrap());
    let pairs = [["left_side", "right_side"], ["cube_z_min", "cube_z_max"]];
    assert_repeats(&turned, &pairs, 0.4, None);
}
