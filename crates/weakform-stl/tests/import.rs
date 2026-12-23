//! STL files that are written here and turned into meshes.

use std::f64::consts::TAU;

use weakform_mesh::{Mesh, MeshOptions, mesh_solid};
use weakform_stl::read_stl;

type Triangle = [[f64; 3]; 3];

fn quad([a, b, c, d]: [[f64; 3]; 4]) -> [Triangle; 2] {
    [[a, b, c], [a, c, d]]
}

/// A cube that is turned inside out for a cavity.
fn cube(low: [f64; 3], size: f64, is_cavity: bool) -> Vec<Triangle> {
    let point = |corner: [usize; 3]| std::array::from_fn(|i| low[i] + size * corner[i] as f64);
    let sides = [
        [[0, 0, 0], [0, 1, 0], [1, 1, 0], [1, 0, 0]],
        [[0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]],
        [[0, 0, 0], [1, 0, 0], [1, 0, 1], [0, 0, 1]],
        [[0, 1, 0], [0, 1, 1], [1, 1, 1], [1, 1, 0]],
        [[0, 0, 0], [0, 0, 1], [0, 1, 1], [0, 1, 0]],
        [[1, 0, 0], [1, 1, 0], [1, 1, 1], [1, 0, 1]],
    ];
    let mut triangles: Vec<Triangle> = sides
        .into_iter()
        .flat_map(|side| quad(side.map(point)))
        .collect();
    if is_cavity {
        triangles.iter_mut().for_each(|triangle| triangle.reverse());
    }
    triangles
}

/// A square plate with a round hole, whose triangles are long and thin.
fn drilled_plate(count: usize) -> Vec<Triangle> {
    let ring = |index: usize, z: f64| {
        let angle = TAU * (index % count) as f64 / count as f64;
        [0.5 * angle.cos(), 0.5 * angle.sin(), z]
    };
    // The outline has a corner for every eighth of the circle.
    let rim = |index: usize, z: f64| {
        let [x, y, _] = ring(index, z);
        let factor = 1.0 / x.abs().max(y.abs());
        [x * factor, y * factor, z]
    };
    (0..count)
        .flat_map(|i| {
            let j = i + 1;
            [
                [ring(i, 1.0), rim(i, 1.0), rim(j, 1.0), ring(j, 1.0)],
                [ring(j, 0.0), rim(j, 0.0), rim(i, 0.0), ring(i, 0.0)],
                [ring(j, 0.0), ring(i, 0.0), ring(i, 1.0), ring(j, 1.0)],
                [rim(i, 0.0), rim(j, 0.0), rim(j, 1.0), rim(i, 1.0)],
            ]
        })
        .flat_map(quad)
        .collect()
}

fn binary(triangles: &[Triangle]) -> Vec<u8> {
    let mut data = b"solid but binary".to_vec();
    data.resize(80, b' ');
    data.extend((triangles.len() as u32).to_le_bytes());
    for triangle in triangles {
        data.extend([0; 12]);
        for x in triangle.iter().flatten() {
            data.extend((*x as f32).to_le_bytes());
        }
        data.extend([0; 2]);
    }
    data
}

fn text(triangles: &[Triangle]) -> Vec<u8> {
    let mut text = "solid part\n".to_owned();
    for triangle in triangles {
        text += "facet normal 0 0 0\nouter loop\n";
        for [x, y, z] in triangle {
            text += &format!("vertex {x:.6e} {y:.6e} {z:.6e}\n");
        }
        text += "endloop\nendfacet\n";
    }
    (text + "endsolid part\n").into_bytes()
}

fn mesh(data: &[u8], size: f64) -> Mesh {
    let solid = read_stl(data, 1e-3).unwrap();
    mesh_solid(&solid, &MeshOptions::with_size(size)).unwrap()
}

fn volume(mesh: &Mesh) -> f64 {
    (0..mesh.cell_count()).map(|c| mesh.cell_measure(c)).sum()
}

#[test]
fn thin_triangles_become_faces() {
    let count = 48;
    let triangles = drilled_plate(count);
    let area = 4.0 - count as f64 / 8.0 * (TAU / count as f64).sin();
    for data in [binary(&triangles), text(&triangles)] {
        let mesh = mesh(&data, 2e-4);
        assert!((volume(&mesh) / (area * 1e-9) - 1.0).abs() < 1e-5);
        // Two ends, four sides and the hole, whose parts are one face.
        assert_eq!(mesh.boundary_names().len(), 7);
        let hole = mesh.boundary("face_3").unwrap();
        let expected = count as f64 * (TAU / 2.0 / count as f64).sin() * 1e-6;
        assert!((mesh.boundary_measure(hole) / expected - 1.0).abs() < 1e-5);
    }
}

#[test]
fn closed_surfaces_become_bodies_and_cavities() {
    let mut triangles = cube([0.0; 3], 3.0, false);
    triangles.extend(cube([3.0, 1.0, 1.0], 1.0, false));
    triangles.extend(cube([1.0; 3], 1.0, true));
    let mesh = mesh(&binary(&triangles), 5e-4);
    assert_eq!(mesh.domain_names(), ["body_1", "body_2"]);
    assert!((volume(&mesh) / 27e-9 - 1.0).abs() < 1e-5);
    let contact = mesh.boundary("body_1/body_2").unwrap();
    assert!((mesh.boundary_measure(contact) / 1e-6 - 1.0).abs() < 1e-5);
}

#[test]
fn mistakes_are_reported() {
    let cube = cube([0.0; 3], 1.0, false);
    let message = |data: &[u8]| read_stl(data, 1e-3).unwrap_err().to_string();
    assert!(message(&binary(&cube[1..])).contains("hole"));
    let mut inverted = cube.clone();
    inverted.iter_mut().for_each(|triangle| triangle.reverse());
    assert!(message(&binary(&inverted)).contains("front sides"));
    inverted[1..].clone_from_slice(&cube[1..]);
    assert!(message(&binary(&inverted)).contains("mixed up"));
    let data = binary(&cube);
    assert!(message(&data[..data.len() - 1]).contains("length"));
    assert!(message(b"solid x\nvertex 1 2 a\n").contains("line 2"));
    assert!(message(b"solid x\nendsolid x\n").contains("no triangles"));
}
