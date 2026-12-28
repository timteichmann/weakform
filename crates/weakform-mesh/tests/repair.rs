//! Solids whose faces do not meet exactly, as many programs write them.

use weakform_geometry::vector::{Point, add, distance, scale};
use weakform_geometry::{Edge, EdgeUse, Face, Solid};
use weakform_mesh::{Mesh, MeshOptions, mesh_solid};
use weakform_solids::{block, cylinder, difference, sphere, together, union};

/// Numbers between -1 and 1 that look random.
struct Noise(u64);

impl Noise {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 % 2_000_001) as f64 / 1e6 - 1.0
    }

    fn offset(&mut self, size: f64) -> Point {
        std::array::from_fn(|_| size / 3.0 * self.next())
    }
}

/// A block with a hole and a ball on top.
fn part() -> Solid {
    let plate = block("plate", [0.0; 3], [2.0, 2.0, 1.0]).unwrap();
    let hole = cylinder("hole", [0.6, 0.6, -1.0], [0.0, 0.0, 3.0], 0.3).unwrap();
    let ball = sphere("ball", [1.4, 1.4, 1.0], 0.4).unwrap();
    let plate = difference("part", &[&plate, &hole]).unwrap();
    union("part", &[&plate, &ball]).unwrap()
}

/// Gives every face vertices and edges of its own, which miss those of the others.
fn torn(solid: &Solid, gap: f64) -> Solid {
    let mut noise = Noise(88_172_645_463_325_252);
    let mut result = Solid {
        faces: solid.faces.clone(),
        bodies: solid.bodies.clone(),
        ..Solid::default()
    };
    for face in &mut result.faces {
        let mut vertices = std::collections::HashMap::new();
        let mut edges = std::collections::HashMap::new();
        for own in face.loops.iter_mut().flatten() {
            let first = result.edges.len();
            let index = *edges.entry(own.edge).or_insert(first);
            if index == first {
                let mut edge = solid.edges[own.edge].clone();
                for vertex in &mut edge.vertices {
                    *vertex = *vertices.entry(*vertex).or_insert_with(|| {
                        let place = add(solid.vertices[*vertex], noise.offset(gap));
                        result.vertices.push(place);
                        result.vertices.len() - 1
                    });
                }
                result.edges.push(edge);
            }
            own.edge = index;
        }
    }
    result
}

fn measure(solid: &Solid) -> (f64, Mesh) {
    let mesh = mesh_solid(solid, &MeshOptions::with_size(0.4)).unwrap();
    let volume = (0..mesh.cell_count()).map(|c| mesh.cell_measure(c)).sum();
    (volume, mesh)
}

#[test]
fn gaps_between_faces_are_closed() {
    let whole = part();
    let (volume, mesh) = measure(&whole);
    let size = whole.diagonal();
    for gap in [1e-7, 1e-5, 3e-4] {
        let torn = torn(&whole, gap * size);
        assert!(torn.validate().is_err());
        let (solid, repairs) = torn.repaired().unwrap();
        println!("{gap}: {:?}", repairs.notes());
        assert_eq!(repairs.united_edges, whole.edges.len());
        assert!(repairs.tolerance <= 100.0 * gap * size);
        assert!(repairs.removed_faces.is_empty() && repairs.added_faces.is_empty());
        let (own, new) = measure(&solid);
        assert!(
            (own / volume - 1.0).abs() < 10.0 * gap + 1e-3,
            "{own} {volume}"
        );
        assert_eq!(new.boundary_names(), mesh.boundary_names());
    }
    // Solids without gaps stay as they are.
    let (_, repairs) = whole.repaired().unwrap();
    assert!(repairs.notes().is_empty());
}

/// The index of the face with a name.
fn face(solid: &Solid, name: &str) -> usize {
    let mut faces = solid.faces.iter();
    let names: Vec<&str> = solid.faces.iter().map(|face| face.name.as_str()).collect();
    let found = faces.position(|face| face.name == name);
    found.unwrap_or_else(|| panic!("{name} not in {names:?}"))
}

fn remove_face(solid: &mut Solid, name: &str) {
    let removed = face(solid, name);
    solid.faces.remove(removed);
    for body in &mut solid.bodies {
        body.faces.retain(|&face| face != removed);
        for face in body.faces.iter_mut().filter(|face| **face > removed) {
            *face -= 1;
        }
    }
}

#[test]
fn edges_may_end_within_others() {
    let mut solid = part();
    let volume = measure(&solid).0;
    // One of the two faces at an edge has it in three parts.
    let owner = face(&solid, "plate_x_min");
    let old = solid.faces[owner].loops[0][0];
    let Edge {
        curve, vertices, ..
    } = solid.edges[old.edge].clone();
    let first = solid.vertices.len();
    solid.vertices.extend([curve.point(0.3), curve.point(0.7)]);
    let ends = [vertices[0], first, first + 1, vertices[1]];
    let mut parts = Vec::new();
    for (i, [from, to]) in [[0.0, 0.3], [0.3, 0.7], [0.7, 1.0]].into_iter().enumerate() {
        parts.push(EdgeUse {
            edge: solid.edges.len(),
            reversed: old.reversed,
        });
        solid.edges.push(Edge {
            curve: curve.part(from, to),
            vertices: [ends[i], ends[i + 1]],
            mesh_size: None,
        });
    }
    if old.reversed {
        parts.reverse();
    }
    solid.faces[owner].loops[0].splice(0..1, parts);
    assert!(solid.validate().is_err());
    let (solid, repairs) = solid.repaired().unwrap();
    assert_eq!((repairs.divided_edges, repairs.united_edges), (1, 3));
    assert!((measure(&solid).0 / volume - 1.0).abs() < 1e-3);
}

#[test]
fn openings_are_closed_and_named() {
    let mut solid = part();
    let volume = measure(&solid).0;
    remove_face(&mut solid, "plate_x_min");
    let (solid, repairs) = solid.repaired().unwrap();
    assert_eq!(repairs.added_faces, ["closed_1"]);
    assert_eq!(repairs.notes(), ["Repair: Openings closed: closed_1"]);
    let (own, mesh) = measure(&solid);
    assert!((own / volume - 1.0).abs() < 1e-3);
    let closed = mesh.boundary("closed_1").unwrap();
    assert!((mesh.boundary_measure(closed) - 2.0).abs() < 1e-9);
    // Without the side of a hole, both of its ends are closed.
    let mut solid = part();
    remove_face(&mut solid, "hole_side");
    let (closed, repairs) = solid.repaired().unwrap();
    assert_eq!(repairs.added_faces.len(), 2);
    assert!(measure(&closed).0 > volume);
}

/// Puts a strip between a face and the one next to it, with ends that are as short as it is
/// narrow.
fn add_strip(solid: &mut Solid, name: &str, width: f64) {
    let owner = face(solid, name);
    let own = solid.faces[owner].loops[0][0];
    let Edge { vertices, .. } = solid.edges[own.edge];
    let first = solid.vertices.len();
    let shift = scale([1.0, 1.0, 1.0], width / 3.0);
    let ends = vertices.map(|v| add(solid.vertices[v], shift));
    solid.vertices.extend(ends);
    let line = |a: usize, b: usize, vertices: &[Point]| Edge {
        curve: weakform_geometry::Curve::Line {
            start: vertices[a],
            end: vertices[b],
        },
        vertices: [a, b],
        mesh_size: None,
    };
    let count = solid.edges.len();
    let new = [
        line(first, first + 1, &solid.vertices),
        line(vertices[0], first, &solid.vertices),
        line(vertices[1], first + 1, &solid.vertices),
    ];
    solid.edges.extend(new);
    solid.faces[owner].loops[0][0].edge = count;
    let forward = |edge: usize, reversed: bool| EdgeUse { edge, reversed };
    solid.faces.push(Face {
        name: "strip".to_owned(),
        surface: solid.faces[owner].surface.clone(),
        loops: vec![vec![
            forward(own.edge, false),
            forward(count + 2, false),
            forward(count, true),
            forward(count + 1, true),
        ]],
        mesh_size: None,
    });
    let count = solid.faces.len();
    let mut bodies = solid.bodies.iter_mut();
    if let Some(body) = bodies.find(|body| body.faces.contains(&owner)) {
        body.faces.push(count - 1);
    }
    assert!(distance(ends[0], solid.vertices[vertices[0]]) < width);
}

#[test]
fn narrow_faces_vanish() {
    let mut solid = part();
    let volume = measure(&solid).0;
    add_strip(&mut solid, "plate_x_min", 1e-5);
    let (solid, repairs) = solid.repaired().unwrap();
    println!("{:?}", repairs.notes());
    assert_eq!(repairs.removed_faces, ["strip"]);
    assert!((measure(&solid).0 / volume - 1.0).abs() < 1e-3);
}

/// A low step and a thin layer have edges that are as short as those of narrow faces.
#[test]
fn only_thin_layers_remain() {
    let plate = block("plate", [0.0; 3], [1.0, 1.0, 0.2]).unwrap();
    let layer = block("layer", [0.3, 0.3, 0.2], [0.6, 0.6, 0.2 + 8e-6]).unwrap();
    for solid in [
        union("both", &[&plate, &layer]).unwrap(),
        together(&[&plate, &layer]).unwrap(),
    ] {
        let count = solid.faces.len();
        let (solid, repairs) = solid.repaired().unwrap();
        assert_eq!(solid.faces.len(), count, "{:?}", repairs.notes());
        // Narrow faces elsewhere vanish nevertheless.
        let mut solid = solid;
        add_strip(&mut solid, "plate_x_min", 8e-6);
        // The ends belong to the face next to it as well.
        let owner = face(&solid, "plate_x_min");
        let ends = [2, 1].map(|i| solid.edges.len() - i);
        let own = solid.faces[owner].loops[0][0];
        let mut row = [(ends[0], false), (own.edge, false), (ends[1], true)];
        if own.reversed {
            row = [2, 1, 0].map(|i| (row[i].0, !row[i].1));
        }
        let row = row.map(|(edge, reversed)| EdgeUse { edge, reversed });
        solid.faces[owner].loops[0].splice(0..1, row);
        solid.validate().unwrap();
        let (solid, repairs) = solid.repaired().unwrap();
        assert_eq!(repairs.removed_faces, ["strip"]);
        assert_eq!(solid.faces.len(), count, "{:?}", repairs.notes());
    }
}

#[test]
fn bodies_that_touch_remain_connected() {
    let plate = block("plate", [0.0; 3], [2.0, 1.0, 0.5]).unwrap();
    let hole = cylinder("hole", [0.5, 0.5, -1.0], [0.0, 0.0, 3.0], 0.3).unwrap();
    let plate = difference("plate", &[&plate, &hole]).unwrap();
    let pin = cylinder("pin", [0.5, 0.5, 0.0], [0.0, 0.0, 1.0], 0.3).unwrap();
    let rest = block("rest", [0.0, 0.0, -0.5], [2.0, 1.0, 0.0]).unwrap();
    let whole = together(&[&plate, &pin, &rest]).unwrap();
    let (volume, mesh) = measure(&whole);
    let (solid, _) = torn(&whole, 1e-5).repaired().unwrap();
    let (own, new) = measure(&solid);
    assert!((own / volume - 1.0).abs() < 1e-4, "{own} {volume}");
    // The order of interfaces follows the cells.
    let names = [&mesh, &new].map(|mesh| {
        let mut names = mesh.boundary_names().to_vec();
        names.sort();
        names
    });
    assert_eq!(names[0], names[1]);
    for name in ["plate/pin", "plate/rest", "pin/rest"] {
        let [a, b] = [&mesh, &new].map(|m| m.boundary_measure(m.boundary(name).unwrap()));
        assert!((a / b - 1.0).abs() < 1e-3, "{name}: {a} {b}");
    }
}
