//! Structured meshes of simple shapes.
//!
//! Boxes are divided into six tetrahedra along their diagonals.

use crate::{Mesh, Point};

/// Meshes the interval between two positions with segments of equal length.
///
/// The boundaries are named `x_min` and `x_max`.
///
/// # Panics
/// If the interval is empty or the number of cells is zero.
pub fn interval_mesh(start: f64, end: f64, count: usize) -> Mesh {
    assert!(start < end && count > 0);
    let vertices = (0..=count)
        .map(|i| [start + (end - start) * i as f64 / count as f64, 0.0, 0.0])
        .collect();
    let cells = (0..count).map(|i| [i, i + 1]).collect();
    let names = ["x_min", "x_max"].map(String::from).to_vec();
    Mesh::new(vertices, cells, names, |facet| match facet[0] {
        0 => Some(0),
        v if v == count => Some(1),
        _ => None,
    })
}

/// Meshes the rectangle between two corners with `divisions` blocks per axis.
///
/// The boundaries are named `x_min`, `x_max`, `y_min` and `y_max`.
///
/// # Panics
/// If the rectangle is empty or a number of divisions is zero.
pub fn rectangle_mesh(low: [f64; 2], high: [f64; 2], divisions: [usize; 2]) -> Mesh {
    assert!(low[0] < high[0] && low[1] < high[1]);
    assert!(divisions.iter().all(|&n| n > 0));
    let [nx, ny] = divisions;
    let vertex = |i: usize, j: usize| i + (nx + 1) * j;
    let grid_position = |v: usize| [v % (nx + 1), v / (nx + 1)];
    let vertices: Vec<Point> = (0..(nx + 1) * (ny + 1))
        .map(|v| {
            let position = grid_position(v);
            let [x, y] = [0, 1]
                .map(|a| low[a] + (high[a] - low[a]) * position[a] as f64 / divisions[a] as f64);
            [x, y, 0.0]
        })
        .collect();
    let mut cells = Vec::with_capacity(2 * nx * ny);
    for j in 0..ny {
        for i in 0..nx {
            let [a, b, c, d] = [
                vertex(i, j),
                vertex(i + 1, j),
                vertex(i + 1, j + 1),
                vertex(i, j + 1),
            ];
            // Alternating diagonals avoid a preferred direction.
            if (i + j) % 2 == 0 {
                cells.extend([[a, b, c], [a, c, d]]);
            } else {
                cells.extend([[a, b, d], [b, c, d]]);
            }
        }
    }
    let names = ["x_min", "x_max", "y_min", "y_max"];
    Mesh::new(vertices, cells, names.map(String::from).to_vec(), |facet| {
        (0..4).find(|side| {
            let (axis, end) = (side / 2, (side % 2) * divisions[side / 2]);
            facet.iter().all(|&v| grid_position(v)[axis] == end)
        })
    })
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
        let positions = face.iter().map(|&v| grid_position(v));
        (0..6).find(|side| {
            let (axis, end) = (side / 2, (side % 2) * divisions[side / 2]);
            positions.clone().all(|p| p[axis] == end)
        })
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn low_dimensional_meshes_are_consistent() {
        let line = interval_mesh(1.0, 3.0, 4);
        let rectangle = rectangle_mesh([0.0, -1.0], [2.0, 2.0], [3, 5]);
        for (mesh, size) in [(&line, 2.0), (&rectangle, 6.0)] {
            let total: f64 = (0..mesh.cell_count()).map(|c| mesh.cell_measure(c)).sum();
            assert!((total - size).abs() < 1e-12);
            // The normals of a closed boundary add up to zero.
            let mut sum = [0.0; 3];
            for facet in mesh.boundary_facets() {
                let (normal, area) = mesh.facet_normal(facet.cell, facet.facet);
                for i in 0..3 {
                    sum[i] += normal[i] * area;
                }
                assert!(mesh.neighbor(facet.cell, facet.facet).is_none());
            }
            assert!(sum.iter().all(|s| s.abs() < 1e-12), "{sum:?}");
        }
        let side = rectangle.boundary("x_max").unwrap();
        assert!((rectangle.boundary_measure(side) - 3.0).abs() < 1e-12);
        assert_eq!(rectangle.edges().len(), 3 * 6 + 5 * 4 + 15);
    }
}
