//! Shapes that are only known by loose triangles.

use std::f64::consts::PI;

use weakform_geometry::Solid;
use weakform_geometry::vector::{Point, add, cross, distance, dot, scale, sub, unit};
use weakform_mesh::{LooseSurface, LooseTriangle, Mesh, MeshError, MeshOptions, quality};
use weakform_solids::{block, cylinder, difference, sphere};

fn volume(mesh: &Mesh) -> f64 {
    (0..mesh.cell_count()).map(|c| mesh.cell_measure(c)).sum()
}

fn lowest_quality(mesh: &Mesh) -> f64 {
    let qualities = (0..mesh.cell_count()).map(|c| quality(mesh.cell_points(c)));
    qualities.fold(1.0, f64::min)
}

fn surface(solid: &Solid, size: f64) -> LooseSurface {
    let surface = LooseSurface::new(solid, &MeshOptions::with_size(size));
    assert!(surface.missing.is_empty());
    surface
}

fn wrap(surface: &LooseSurface, width: f64, size: f64) -> Mesh {
    let start = std::time::Instant::now();
    let mesh = surface
        .wrapped(width, &MeshOptions::with_size(size))
        .unwrap();
    println!(
        "{} triangles, width {width}: {} cells, volume {:.5}, quality {:.3}, {:?}, {:.2} s",
        surface.triangles.len(),
        mesh.cell_count(),
        volume(&mesh),
        lowest_quality(&mesh),
        mesh.boundary_names(),
        start.elapsed().as_secs_f64()
    );
    mesh
}

#[test]
fn blocks_keep_their_edges() {
    let solid = block("block", [0.0; 3], [2.0, 1.0, 1.0]).unwrap();
    let mesh = wrap(&surface(&solid, 0.3), 0.08, 0.3);
    assert!((volume(&mesh) / 2.0 - 1.0).abs() < 0.01);
    assert_eq!(mesh.boundary_names().len(), 6);
    let side = mesh.boundary("block_x_min").unwrap();
    assert!((mesh.boundary_measure(side) - 1.0).abs() < 0.02);
    assert!(lowest_quality(&mesh) > 0.05);
}

#[test]
fn round_shapes_with_holes_are_closed() {
    let ball = sphere("ball", [0.0; 3], 1.0).unwrap();
    let mut loose = surface(&ball, 0.15);
    // A hole with a diameter of about 0.5 at the top.
    let count = loose.triangles.len();
    loose
        .triangles
        .retain(|t| t.corners.iter().all(|p| p[2] < 0.99));
    assert!(loose.triangles.len() < count);
    let narrow = loose.wrapped(0.12, &MeshOptions::with_size(0.3));
    assert_eq!(narrow.unwrap_err(), MeshError::Open);
    // A smaller one: the triangles around a point are missing.
    let mut loose = surface(&ball, 0.15);
    let top = loose.triangles.iter().flat_map(|t| &t.corners);
    let top = *top.max_by(|a, b| a[2].total_cmp(&b[2])).unwrap();
    loose
        .triangles
        .retain(|t| t.corners.iter().all(|p| distance(*p, top) > 1e-9));
    let mesh = wrap(&loose, 0.17, 0.2);
    assert!((volume(&mesh) / (4.0 / 3.0 * PI) - 1.0).abs() < 0.02);
    assert!(lowest_quality(&mesh) > 0.05);
}

#[test]
fn torn_and_crossing_faces_do_no_harm() {
    let plate = block("plate", [0.0; 3], [2.0, 2.0, 0.6]).unwrap();
    let hole = cylinder("hole", [0.7, 0.7, -1.0], [0.0, 0.0, 3.0], 0.4).unwrap();
    let plate = difference("plate", &[&plate, &hole]).unwrap();
    let mut loose = surface(&plate, 0.2);
    // All triangles become a little larger or smaller and turn around at random.
    for (index, triangle) in loose.triangles.iter_mut().enumerate() {
        let corners = &mut triangle.corners;
        let center = scale(corners.iter().copied().fold([0.0; 3], add), 1.0 / 3.0);
        let factor = 0.95 + 0.02 * (index % 6) as f64;
        *corners = corners.map(|p| add(center, scale(sub(p, center), factor)));
        triangle.bends = triangle.bends.map(|bend| scale(bend, factor));
        if index % 3 == 0 {
            triangle.corners.swap(0, 1);
            triangle.bends.swap(1, 2);
        }
    }
    // A second block that crosses the first one, without a common edge.
    let rib = block("rib", [1.3, 0.3, 0.3], [1.6, 1.7, 1.2]).unwrap();
    let rib = surface(&rib, 0.2);
    let first = loose.names.len();
    loose.names.extend(rib.names);
    loose
        .triangles
        .extend(rib.triangles.iter().map(|t| LooseTriangle {
            name: first + t.name,
            ..*t
        }));
    let mesh = wrap(&loose, 0.08, 0.25);
    let exact = (4.0 - PI * 0.16) * 0.6 + 0.3 * 1.4 * 0.6;
    assert!((volume(&mesh) / exact - 1.0).abs() < 0.02);
    let hole = mesh.boundary("hole_side").unwrap();
    assert!((mesh.boundary_measure(hole) / (2.0 * PI * 0.4 * 0.6) - 1.0).abs() < 0.05);
    assert!(lowest_quality(&mesh) > 0.03);
}

#[test]
fn surfaces_without_names_get_some() {
    let solid = block("block", [0.0; 3], [1.0; 3]).unwrap();
    let mut loose = surface(&solid, 0.3);
    loose.names.clear();
    let mesh = wrap(&loose, 0.1, 0.3);
    assert_eq!(mesh.boundary_names().len(), 6);
    let flat = |corners: [Point; 3]| {
        let [a, b, c] = corners;
        unit(cross(sub(b, a), sub(c, a))).unwrap()
    };
    let normal = flat(loose.triangles[0].corners);
    assert!(dot(normal, normal) > 0.99 && distance(normal, [0.0; 3]) > 0.9);
}

#[test]
fn tiny_widths_are_errors() {
    let triangle = [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 1.0]];
    let surface = LooseSurface::from_triangles(&[triangle]);
    let result = surface.wrapped(1e-20, &MeshOptions::with_size(0.1));
    assert!(matches!(result, Err(MeshError::TooLarge { .. })));
}
