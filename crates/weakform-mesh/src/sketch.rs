use weakform_geometry::Sketch;
use weakform_geometry::hash::HashMap;
use weakform_geometry::vector::{add, scale};

use crate::delaunay2::sorted2;
use crate::predicates::orient2;
use crate::surface::SurfaceMesh;
use crate::{Mesh, MeshError, MeshOptions, Point, Wishes};

/// Meshes a sketch with triangles.
///
/// Domains of the mesh are the domains of the sketch, and boundaries are its edges.
pub fn mesh_sketch(sketch: &Sketch, options: &MeshOptions) -> Result<Mesh, MeshError> {
    mesh_sketch_with(sketch, options, &Wishes::default())
}

/// Like [`mesh_sketch`] with further sizes.
pub fn mesh_sketch_with(
    sketch: &Sketch,
    options: &MeshOptions,
    wishes: &Wishes,
) -> Result<Mesh, MeshError> {
    options.validate()?;
    // Curves that cross are the most likely reason of any failure.
    try_mesh_sketch(sketch, options, wishes).map_err(|error| match error {
        MeshError::TooLarge { .. } => error,
        _ => find_crossing(sketch).unwrap_or(error),
    })
}

/// Finds two curves that cross away from their ends.
fn find_crossing(sketch: &Sketch) -> Option<MeshError> {
    const PARTS: usize = 64;
    let edges = &sketch.geometry().edges;
    let paths: Vec<Vec<Point>> = edges
        .iter()
        .map(|edge| {
            let points = (0..=PARTS).map(|i| edge.curve.point(i as f64 / PARTS as f64));
            points.collect()
        })
        .collect();
    let flat = |p: Point| [p[0], p[1]];
    let is_crossed = |[a, b]: [Point; 2], [c, d]: [Point; 2]| {
        let side = |a, b, c| orient2(flat(a), flat(b), flat(c));
        side(a, b, c) * side(a, b, d) < 0.0 && side(c, d, a) * side(c, d, b) < 0.0
    };
    for (i, first) in paths.iter().enumerate() {
        for (j, second) in paths[..i].iter().enumerate() {
            for a in first.windows(2) {
                for b in second.windows(2) {
                    if is_crossed([a[0], a[1]], [b[0], b[1]]) {
                        let names = sketch.edge_names();
                        return Some(MeshError::Crossing {
                            curves: [names[j].clone(), names[i].clone()],
                            point: flat(scale(add(a[0], a[1]), 0.5)),
                        });
                    }
                }
            }
        }
    }
    None
}

fn try_mesh_sketch(
    sketch: &Sketch,
    options: &MeshOptions,
    wishes: &Wishes,
) -> Result<Mesh, MeshError> {
    let geometry = sketch.geometry();
    let mut surface = SurfaceMesh::new(geometry, sketch.repeated(), &[], options, wishes)?;
    surface.improve_boundary_triangles()?;

    let mut boundary_names: Vec<String> = Vec::new();
    let mut boundary_of = Vec::new();
    for name in sketch.edge_names() {
        let known = boundary_names.iter().position(|other| other == name);
        boundary_of.push(known.unwrap_or(boundary_names.len()));
        if known.is_none() {
            boundary_names.push(name.clone());
        }
    }
    let segments: HashMap<[usize; 2], usize> = surface
        .edge_segments()
        .map(|(edge, segment)| (sorted2(segment), boundary_of[edge]))
        .collect();
    let (mut cells, domains): (Vec<[usize; 3]>, Vec<usize>) = surface
        .triangles()
        .map(|(cell, faces)| (cell, faces[0]))
        .unzip();
    if cells.iter().flatten().any(|&v| v >= surface.points.len()) {
        // The outside of the sketch counts as a part of a domain.
        return Err(MeshError::Inconsistent);
    }
    // Edges that belong to no domain leave unused points behind.
    let mut indices = vec![usize::MAX; surface.points.len()];
    let mut points: Vec<Point> = Vec::new();
    for vertex in cells.iter_mut().flatten() {
        if indices[*vertex] == usize::MAX {
            indices[*vertex] = points.len();
            points.push(surface.points[*vertex]);
        }
        *vertex = indices[*vertex];
    }
    let segments: HashMap<[usize; 2], usize> = segments
        .into_iter()
        .map(|(segment, boundary)| (sorted2(segment.map(|v| indices[v])), boundary))
        .collect();
    let flat = |p: Point| [p[0], p[1]];
    let is_positive = |cell: &[usize; 3]| {
        orient2(
            flat(points[cell[0]]),
            flat(points[cell[1]]),
            flat(points[cell[2]]),
        ) > 0.0
    };
    if cells.is_empty() || !cells.iter().all(is_positive) {
        return Err(MeshError::Inconsistent);
    }
    let mut mesh = Mesh::new(points, cells, boundary_names, |facet| {
        segments.get(&[facet[0], facet[1]]).copied()
    });
    smooth(&mut mesh);
    if options.curved {
        let middles = surface.edge_middles().into_iter();
        let own = |ends: [usize; 2]| sorted2(ends.map(|v| indices[v]));
        mesh.bend_edges(&middles.map(|(ends, middle)| (own(ends), middle)).collect());
    }
    let names = geometry
        .faces
        .iter()
        .map(|face| face.name.clone())
        .collect();
    Ok(mesh.with_domains(names, &domains))
}

/// Moves inner vertices towards the middle of their neighbors where that is safe.
///
/// This is Laplacian smoothing with a limit for the worst triangle.
fn smooth(mesh: &mut Mesh) {
    let mut around: Vec<Vec<[usize; 3]>> = vec![Vec::new(); mesh.vertices().len()];
    for cell in 0..mesh.cell_count() {
        let v = mesh.cell_vertices(cell);
        for i in 0..3 {
            around[v[i]].push([v[i], v[(i + 1) % 3], v[(i + 2) % 3]]);
        }
    }
    let shape = |[a, b, c]: [Point; 3]| {
        let sides = [[a, b], [b, c], [c, a]];
        let squares: f64 = sides
            .iter()
            .map(|[p, q]| (p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2))
            .sum();
        ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])) / squares
    };
    for _ in 0..3 {
        let old = mesh.vertices().to_vec();
        // Vertices move one after another, so each one sees the previous moves.
        let positions = std::cell::RefCell::new(old);
        mesh.move_interior_vertices(|index, point| {
            let mut positions = positions.borrow_mut();
            let triangles = &around[index];
            let worst = |center: Point| {
                triangles
                    .iter()
                    .map(|&[_, b, c]| shape([center, positions[b], positions[c]]))
                    .fold(f64::INFINITY, f64::min)
            };
            let sum = triangles
                .iter()
                .fold([0.0; 3], |sum, t| add(sum, positions[t[1]]));
            let center = scale(sum, 1.0 / triangles.len().max(1) as f64);
            if !triangles.is_empty() && worst(center) > worst(point) {
                positions[index] = center;
            }
            positions[index]
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn crossing_curves_are_named() {
        let mut sketch = Sketch::default();
        let square = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let sides = sketch.polygon(&square, &["south", "east", "north", "west"]);
        let hole = sketch.circle("hole", [0.9, 0.5], 0.2);
        sketch.domain("plate", &[&sides, &[hole]]);
        match mesh_sketch(&sketch, &MeshOptions::with_size(0.1)) {
            Err(MeshError::Crossing { curves, point }) => {
                assert_eq!(curves, ["east", "hole"]);
                assert!((point[0] - 1.0).abs() < 0.03, "{point:?}");
            }
            other => panic!("{:?}", other.map(|mesh| mesh.cell_count())),
        }
    }

    #[test]
    fn sizes_may_hardly_grow() {
        let mut sketch = Sketch::default();
        let square = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let sides = sketch.polygon(&square, &["south", "east", "north", "west"]);
        sketch.refine(sides[0], 0.02);
        sketch.domain("plate", &[&sides]);
        let options = MeshOptions {
            growth: 1e-9,
            ..MeshOptions::with_size(0.2)
        };
        let count = mesh_sketch(&sketch, &options).unwrap().cell_count() as f64;
        // About as many equilateral triangles as with this size everywhere.
        let wanted = 4.0 / 3_f64.sqrt() / (0.02 * 0.02);
        assert!((0.5..2.0).contains(&(count / wanted)), "{count}");
    }

    #[test]
    fn thin_regions_between_two_edges_remain() {
        // A flat arc above a line between the same points, both shorter than a cell.
        let mut sketch = Sketch::default();
        let [a, b] = [-0.6, 0.6].map(|x| sketch.point(x, 0.0));
        let line = sketch.line("line", a, b);
        let arc = sketch.arc("arc", [0.0, -0.8], b, a);
        sketch.domain("sliver", &[&[line, arc]]);
        let options = MeshOptions {
            max_angle: 3.0,
            ..MeshOptions::with_size(9.0)
        };
        let mesh = mesh_sketch(&sketch, &options).unwrap();
        let area: f64 = (0..mesh.cell_count()).map(|c| mesh.cell_measure(c)).sum();
        // A segment of a circle with a radius of 1.
        let exact = 0.6f64.asin() - 0.48;
        assert!((area / exact - 1.0).abs() < 0.01, "{area} {exact}");
    }

    fn smallest_angle(mesh: &Mesh) -> f64 {
        (0..mesh.cell_count())
            .flat_map(|cell| {
                let p = mesh.cell_points(cell);
                (0..3).map(move |i| {
                    let [a, b, c] = [0, 1, 2].map(|k| p[(i + k) % 3]);
                    let u = [b[0] - a[0], b[1] - a[1]];
                    let v = [c[0] - a[0], c[1] - a[1]];
                    (u[0] * v[1] - u[1] * v[0]).atan2(u[0] * v[0] + u[1] * v[1])
                })
            })
            .fold(f64::INFINITY, f64::min)
            .to_degrees()
    }

    #[test]
    fn domains_share_an_interface() {
        // A disc inside of a plate with a hole.
        let mut sketch = Sketch::default();
        let outer = sketch.polygon(
            &[[0.0, 0.0], [3.0, 0.0], [3.0, 2.0], [0.0, 2.0]],
            &["bottom", "side", "top", "side"],
        );
        let disc = sketch.circle("interface", [1.0, 1.0], 0.5);
        let hole = sketch.circle("hole", [2.3, 1.0], 0.1);
        sketch.domain("plate", &[&outer, &[disc], &[hole]]);
        sketch.domain("disc", &[&[disc]]);
        for size in [0.5, 0.1] {
            let mesh = mesh_sketch(&sketch, &MeshOptions::with_size(size)).unwrap();
            let angle = smallest_angle(&mesh);
            println!("{} cells, smallest angle {angle:.1}", mesh.cell_count());
            assert!(angle > 20.0, "{angle}");
            assert_eq!(
                mesh.boundary_names(),
                ["bottom", "side", "top", "interface", "hole"]
            );
            let area = |name: &str| -> f64 {
                let domain = mesh.domain(name).unwrap();
                (0..mesh.cell_count())
                    .filter(|&c| mesh.cell_domain(c) == domain)
                    .map(|c| mesh.cell_measure(c))
                    .sum()
            };
            let circle = std::f64::consts::PI * 0.25;
            assert!((area("disc") / circle - 1.0).abs() < 0.04);
            assert!((area("plate") + area("disc") - 6.0 + 0.0314).abs() < 2e-3);
            let side = mesh.boundary("side").unwrap();
            assert!((mesh.boundary_measure(side) - 4.0).abs() < 1e-12);
            let interface = mesh.boundary("interface").unwrap();
            assert!(mesh.boundary_measure(interface) > 3.0);
            for facet in mesh.boundary_facets() {
                let inner = mesh.neighbor(facet.cell, facet.facet).is_some();
                assert_eq!(inner, facet.boundary == interface);
            }
        }
    }
}
