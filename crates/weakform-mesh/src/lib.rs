//! Tetrahedral meshes and their generation.

use std::collections::HashMap;

use weakform_geometry::vector::{cross, norm, sub};

mod delaunay2;
mod delaunay3;
mod optimize;
mod predicates;
mod size;
mod surface;
mod volume;

pub use optimize::quality;
pub use volume::{MeshError, MeshOptions, mesh_solid};
pub use weakform_geometry::vector::Point;

/// Vertices of each face of a tetrahedron, face `i` being opposite vertex `i`.
/// They are ordered counterclockwise when seen from outside.
pub const FACE_VERTICES: [[usize; 3]; 4] = [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]];

/// End points of each edge of a tetrahedron.
pub const EDGE_VERTICES: [[usize; 2]; 6] = [[0, 1], [1, 2], [2, 0], [0, 3], [1, 3], [2, 3]];

/// Identifies a named part of the boundary of a mesh.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct BoundaryId(pub usize);

/// A face of a cell that lies on the boundary of the mesh.
#[derive(Clone, Copy, Debug)]
pub struct BoundaryFace {
    pub cell: usize,
    /// Index into [`FACE_VERTICES`].
    pub local_face: usize,
    pub boundary: BoundaryId,
}

/// A conforming tetrahedral mesh with positively oriented cells.
#[derive(Clone, Debug)]
pub struct Mesh {
    vertices: Vec<Point>,
    cells: Vec<[usize; 4]>,
    edges: Vec<[usize; 2]>,
    cell_edges: Vec<[usize; 6]>,
    boundary_faces: Vec<BoundaryFace>,
    boundary_names: Vec<String>,
}

impl Mesh {
    /// Builds a mesh from its cells.
    ///
    /// `classify` assigns each boundary face, given by its vertex indices, to an
    /// entry of `boundary_names`.
    ///
    /// # Panics
    /// If a cell is degenerate or inverted, or more than two cells share a face.
    pub fn new(
        vertices: Vec<Point>,
        cells: Vec<[usize; 4]>,
        boundary_names: Vec<String>,
        classify: impl Fn([usize; 3]) -> usize,
    ) -> Self {
        let mut edges = Vec::new();
        let mut edge_ids = HashMap::new();
        let mut cell_edges = Vec::with_capacity(cells.len());
        let mut faces: HashMap<[usize; 3], (usize, usize, usize)> = HashMap::new();
        for (index, cell) in cells.iter().enumerate() {
            let volume = signed_volume(cell.map(|v| vertices[v]));
            assert!(volume > 0.0, "cell {index} has volume {volume}");
            cell_edges.push(EDGE_VERTICES.map(|[a, b]| {
                let edge = [cell[a].min(cell[b]), cell[a].max(cell[b])];
                *edge_ids.entry(edge).or_insert_with(|| {
                    edges.push(edge);
                    edges.len() - 1
                })
            }));
            for (local_face, face) in FACE_VERTICES.iter().enumerate() {
                let mut key = face.map(|v| cell[v]);
                key.sort_unstable();
                faces.entry(key).or_insert((index, local_face, 0)).2 += 1;
            }
        }
        let mut boundary_faces = Vec::new();
        for (key, (cell, local_face, count)) in faces {
            assert!(count <= 2, "face {key:?} is shared by {count} cells");
            if count == 1 {
                let boundary = classify(key);
                assert!(boundary < boundary_names.len());
                boundary_faces.push(BoundaryFace {
                    cell,
                    local_face,
                    boundary: BoundaryId(boundary),
                });
            }
        }
        // Hash map iteration order is random; sorting keeps results reproducible.
        boundary_faces.sort_unstable_by_key(|face| (face.cell, face.local_face));
        Mesh {
            vertices,
            cells,
            edges,
            cell_edges,
            boundary_faces,
            boundary_names,
        }
    }

    pub fn vertices(&self) -> &[Point] {
        &self.vertices
    }

    pub fn cells(&self) -> &[[usize; 4]] {
        &self.cells
    }

    pub fn edges(&self) -> &[[usize; 2]] {
        &self.edges
    }

    /// Edge indices of each cell, ordered like [`EDGE_VERTICES`].
    pub fn cell_edges(&self) -> &[[usize; 6]] {
        &self.cell_edges
    }

    pub fn boundary_faces(&self) -> &[BoundaryFace] {
        &self.boundary_faces
    }

    pub fn boundary_names(&self) -> &[String] {
        &self.boundary_names
    }

    pub fn boundary(&self, name: &str) -> Option<BoundaryId> {
        self.boundary_names
            .iter()
            .position(|other| other == name)
            .map(BoundaryId)
    }

    pub fn cell_points(&self, cell: usize) -> [Point; 4] {
        self.cells[cell].map(|v| self.vertices[v])
    }

    /// Total area of the faces of a boundary.
    pub fn boundary_area(&self, boundary: BoundaryId) -> f64 {
        self.boundary_faces
            .iter()
            .filter(|face| face.boundary == boundary)
            .map(|face| {
                let points = self.cell_points(face.cell);
                let [a, b, c] = FACE_VERTICES[face.local_face].map(|v| points[v]);
                norm(cross(sub(b, a), sub(c, a))) / 2.0
            })
            .sum()
    }

    /// Moves every vertex that is not on the boundary.
    ///
    /// # Panics
    /// If the movement inverts a cell.
    pub fn move_interior_vertices(&mut self, movement: impl Fn(usize, Point) -> Point) {
        let mut on_boundary = vec![false; self.vertices.len()];
        for face in &self.boundary_faces {
            for v in FACE_VERTICES[face.local_face] {
                on_boundary[self.cells[face.cell][v]] = true;
            }
        }
        for (index, vertex) in self.vertices.iter_mut().enumerate() {
            if !on_boundary[index] {
                *vertex = movement(index, *vertex);
            }
        }
        for cell in 0..self.cells.len() {
            assert!(
                signed_volume(self.cell_points(cell)) > 0.0,
                "cell {cell} was inverted"
            );
        }
    }
}

pub fn signed_volume([a, b, c, d]: [Point; 4]) -> f64 {
    let [u, v, w] = [b, c, d].map(|p| [p[0] - a[0], p[1] - a[1], p[2] - a[2]]);
    (u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
        + u[2] * (v[0] * w[1] - v[1] * w[0]))
        / 6.0
}

/// Meshes the box from the origin to `size` with `divisions` blocks per axis.
///
/// The boundaries are named `x_min`, `x_max`, `y_min`, `y_max`, `z_min` and `z_max`.
///
/// # Panics
/// If a size is not positive and finite or a number of divisions is zero.
pub fn box_mesh(size: [f64; 3], divisions: [usize; 3]) -> Mesh {
    assert!(size.iter().all(|&s| s > 0.0 && s.is_finite()));
    assert!(divisions.iter().all(|&n| n > 0));
    let [nx, ny, nz] = divisions;
    let vertex = |[i, j, k]: [usize; 3]| i + (nx + 1) * (j + (ny + 1) * k);
    let grid_position = |v: usize| {
        [
            v % (nx + 1),
            v / (nx + 1) % (ny + 1),
            v / ((nx + 1) * (ny + 1)),
        ]
    };
    let vertices = (0..(nx + 1) * (ny + 1) * (nz + 1))
        .map(|v| {
            let position = grid_position(v);
            [0, 1, 2].map(|a| size[a] * position[a] as f64 / divisions[a] as f64)
        })
        .collect();

    // Each block is split into six tetrahedra around its diagonal, one per order
    // of walking along the axes. Neighboring blocks then agree on shared faces.
    const WALKS: [([usize; 3], bool); 6] = [
        ([0, 1, 2], true),
        ([1, 2, 0], true),
        ([2, 0, 1], true),
        ([0, 2, 1], false),
        ([1, 0, 2], false),
        ([2, 1, 0], false),
    ];
    let mut cells = Vec::with_capacity(6 * nx * ny * nz);
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                for (walk, positive) in WALKS {
                    let mut corner = [i, j, k];
                    let mut cell = [vertex(corner); 4];
                    for (step, axis) in walk.into_iter().enumerate() {
                        corner[axis] += 1;
                        cell[step + 1] = vertex(corner);
                    }
                    if !positive {
                        cell.swap(1, 2);
                    }
                    cells.push(cell);
                }
            }
        }
    }
    let names = ["x_min", "x_max", "y_min", "y_max", "z_min", "z_max"];
    Mesh::new(vertices, cells, names.map(String::from).to_vec(), |face| {
        let positions = face.map(grid_position);
        (0..6)
            .find(|side| {
                let (axis, end) = (side / 2, (side % 2) * divisions[side / 2]);
                positions.iter().all(|p| p[axis] == end)
            })
            .expect("boundary faces of a box lie on one of its sides")
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn box_has_expected_volume_and_topology() {
        let mesh = box_mesh([2.0, 3.0, 0.5], [3, 4, 2]);
        let volume: f64 = (0..mesh.cells().len())
            .map(|c| signed_volume(mesh.cell_points(c)))
            .sum();
        assert!((volume - 3.0).abs() < 1e-12);
        assert_eq!(mesh.cells().len(), 6 * 24);
        // Two triangles per block side on the surface.
        assert_eq!(mesh.boundary_faces().len(), 2 * 2 * (12 + 6 + 8));
        // Euler characteristic of a ball: V - E + F - C = 1.
        let faces = (4 * mesh.cells().len() + mesh.boundary_faces().len()) / 2;
        let euler = (mesh.vertices().len() + faces) as i64
            - (mesh.edges().len() + mesh.cells().len()) as i64;
        assert_eq!(euler, 1);
    }

    #[test]
    fn boundary_faces_are_on_their_side() {
        let mesh = box_mesh([1.0, 1.0, 1.0], [2, 2, 2]);
        let x_max = mesh.boundary("x_max").unwrap();
        let faces: Vec<_> = mesh
            .boundary_faces()
            .iter()
            .filter(|face| face.boundary == x_max)
            .collect();
        assert_eq!(faces.len(), 8);
        for face in faces {
            for v in FACE_VERTICES[face.local_face] {
                assert_eq!(mesh.cell_points(face.cell)[v][0], 1.0);
            }
        }
        assert!(mesh.boundary("nowhere").is_none());
    }
}
