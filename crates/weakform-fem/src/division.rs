//! How cells are divided between the control volumes around their corners.
//!
//! The boundaries between the volumes run through the middles of the edges, one point of
//! each side, and one point inside of the cell.

use weakform_geometry::vector::{cross, dot, norm, sub};
use weakform_mesh::{EDGE_VERTICES, Mesh, Point, facet_vertices};

/// Weights of the corners of a cell, for a place in it or the mean over a part of it.
pub(crate) type Weights = [f64; 4];

/// The points of a cell where the volumes around its corners meet.
#[derive(Clone, Debug)]
pub(crate) struct Division {
    corners: usize,
    center: Weights,
    /// Those of the sides, each opposite to a corner. In a plane, these are the middles of the
    /// edges.
    sides: [Weights; 4],
    /// One if the inner point is the middle of the cell, and zero for blocks.
    evenness: f64,
}

/// Equal weights for some corners.
pub(crate) fn middle(corners: &[usize]) -> Weights {
    let mut weights = [0.0; 4];
    for &corner in corners {
        weights[corner] = 1.0 / corners.len() as f64;
    }
    weights
}

impl Division {
    /// All parts of a cell are equal.
    pub fn equal(dimension: usize) -> Self {
        let corners = dimension + 1;
        let mut sides = [[0.0; 4]; 4];
        for (side, point) in sides[..corners].iter_mut().enumerate() {
            *point = middle(facet_vertices(dimension, side));
        }
        Division {
            corners,
            center: middle(&[0, 1, 2, 3][..corners]),
            sides,
            evenness: 1.0,
        }
    }

    /// Volumes in layers of flat cells are blocks, which only have faces towards the next ones
    /// along and across the layer.
    ///
    /// With equal parts, a third of the area along the layer would lie between volumes that are
    /// neighbors by a diagonal, and anything that changes along it would seem to flow
    /// across. The points of flat triangles are therefore the centers of the smallest circles
    /// around them. Those of flat tetrahedra are the means of the points of their sides, of which
    /// only the large ones along the layer count.
    ///
    /// Other cells keep equal parts, for which fluxes that change linearly are exact. In
    /// between, the points move gradually.
    pub fn of_layers(mesh: &Mesh, cell: usize) -> Self {
        /// Ratio of height and length below which the points begin to move. Parts of cubes
        /// keep equal parts.
        const FLAT: f64 = 0.45;
        let places = mesh.cell_points(cell);
        let mut division = Division::equal(mesh.dimension());
        let count = division.corners;
        let share = |corners: &[usize]| {
            let share = 1.0 - (flatness(corners, &places) / FLAT).powi(2);
            share.max(0.0)
        };
        let point = |corners: &[usize], center: &dyn Fn() -> Weights| {
            let equal = middle(corners);
            let share = share(corners);
            if share == 0.0 {
                return equal;
            }
            let center = center();
            std::array::from_fn(|i| equal[i] + share * (center[i] - equal[i]))
        };
        let all = &[0, 1, 2, 3][..count];
        if count == 3 {
            division.center = point(all, &|| center_of_circle([0, 1, 2], &places));
        } else if count == 4 {
            for side in 0..4 {
                let own = facet_vertices(3, side);
                let center = || center_of_circle([own[0], own[1], own[2]], &places);
                division.sides[side] = point(own, &center);
            }
            let sides = division.sides;
            division.center = point(all, &|| {
                let squares: [f64; 4] = std::array::from_fn(|side| {
                    let own = facet_vertices(3, side);
                    let normal = doubled_area(own, &places);
                    dot(normal, normal)
                });
                let sum: f64 = squares.iter().sum();
                let pairs = || squares.iter().zip(&sides);
                std::array::from_fn(|i| pairs().map(|(w, side)| w * side[i]).sum::<f64>() / sum)
            });
        }
        division.evenness = 1.0 - share(all);
        division
    }

    /// How far fluxes through the part of a side that belongs to a corner count at a place on
    /// the way from there to the middle of the side.
    ///
    /// Fluxes between volumes count at the middle between their centers. For equal parts, the
    /// balance is only exact for fluxes that change linearly if those at the surface count at
    /// a sixth of the way to the other end of an edge, or an eighth of that to each other corner
    /// of a triangle. For blocks, they count at the corner itself.
    pub fn way_to_middle(&self) -> f64 {
        self.evenness
            * match self.corners {
                3 => 1.0 / 3.0,
                4 => 3.0 / 8.0,
                _ => 0.0,
            }
    }

    /// The triangles that form the face between the volumes at both ends of an edge, or its
    /// ends in a plane. The normal by the right hand points from the first to the second volume
    /// in a cell that is positively oriented.
    pub fn face(&self, edge: usize) -> Vec<[Weights; 3]> {
        let [a, b] = EDGE_VERTICES[edge];
        let start = middle(&[a, b]);
        if self.corners < 4 {
            return vec![[start, self.center, self.center]];
        }
        let mut others = (0..4).filter(|&corner| corner != a && corner != b);
        let mut next = || others.next().expect("a tetrahedron has four corners");
        let (mut c, mut d) = (next(), next());
        // The order of all four has to be an even permutation.
        let order = [a, b, c, d];
        let pairs = (0..4).flat_map(|j| (0..j).map(move |i| (i, j)));
        if pairs.filter(|&(i, j)| order[i] > order[j]).count() % 2 == 1 {
            std::mem::swap(&mut c, &mut d);
        }
        // The side with the third corner is opposite to the fourth one.
        vec![
            [start, self.sides[d], self.center],
            [start, self.center, self.sides[c]],
        ]
    }

    /// The share of the cell that belongs to a corner, and its center.
    pub fn share(&self, corner: usize) -> (f64, Weights) {
        let own = middle(&[corner]);
        let others = (0..self.corners).filter(|&other| other != corner);
        let parts = others.flat_map(|other| {
            let half = middle(&[corner, other]);
            let sides = (0..self.corners).filter(move |&side| side != corner && side != other);
            let part = move |side: usize| match self.corners {
                4 => vec![own, half, self.sides[side], self.center],
                _ => vec![own, half, self.center],
            };
            sides.map(part)
        });
        match self.corners {
            2 => (
                0.5,
                std::array::from_fn(|i| 0.5 * (own[i] + self.center[i])),
            ),
            _ => total(parts),
        }
    }

    /// The same for the share of a side of the cell.
    pub fn share_of_side(&self, side: usize, corner: usize) -> f64 {
        if self.corners < 4 {
            return 1.0 / (self.corners - 1) as f64;
        }
        let parts = self.part_of_side(side, corner).into_iter();
        parts.map(|part| share(&part)).sum()
    }

    /// The part of a side of the cell that belongs to one of its corners, as triangles, or as
    /// its ends in a plane.
    pub fn part_of_side(&self, side: usize, corner: usize) -> Vec<[Weights; 3]> {
        let own = middle(&[corner]);
        if self.corners < 4 {
            return vec![[own, self.sides[side], self.sides[side]]];
        }
        let others = facet_vertices(3, side).iter();
        let others = others.filter(|&&other| other != corner);
        let part = |&other: &usize| [own, middle(&[corner, other]), self.sides[side]];
        others.map(part).collect()
    }
}

/// Size and center of some simplices, compared to the one to whose corners the weights belong.
fn total(parts: impl Iterator<Item = Vec<Weights>>) -> (f64, Weights) {
    let (mut size, mut center) = (0.0, [0.0; 4]);
    for part in parts {
        let share = share(&part);
        size += share;
        for (i, total) in center.iter_mut().enumerate() {
            *total += share * part.iter().map(|point| point[i]).sum::<f64>() / part.len() as f64;
        }
    }
    (size, center.map(|x| x / size))
}

/// The size of a simplex compared to the one to whose corners the weights belong.
pub(crate) fn share(points: &[Weights]) -> f64 {
    // A triangle in the side of a tetrahedron has no weights for the corner opposite to it.
    let count = points.len();
    let used: Vec<usize> = (0..4)
        .filter(|&i| points.iter().any(|point| point[i] != 0.0))
        .collect();
    let entry = |row: usize, column: usize| used.get(column).map_or(0.0, |&i| points[row][i]);
    let minor = |rows: [usize; 3], columns: [usize; 3]| {
        let e = |i: usize, j: usize| entry(rows[i], columns[j]);
        e(0, 0) * (e(1, 1) * e(2, 2) - e(1, 2) * e(2, 1))
            - e(0, 1) * (e(1, 0) * e(2, 2) - e(1, 2) * e(2, 0))
            + e(0, 2) * (e(1, 0) * e(2, 1) - e(1, 1) * e(2, 0))
    };
    if used.len() < count {
        return 0.0;
    }
    match count {
        3 => minor([0, 1, 2], [0, 1, 2]).abs(),
        _ => {
            let sum: f64 = (0..4)
                .map(|column| {
                    let mut rest = (0..4).filter(|&other| other != column);
                    let columns = std::array::from_fn(|_| rest.next().expect("three remain"));
                    let sign = if column % 2 == 0 { 1.0 } else { -1.0 };
                    sign * entry(0, column) * minor([1, 2, 3], columns)
                })
                .sum();
            sum.abs()
        }
    }
}

/// The normal of a triangle with twice its area.
fn doubled_area(corners: &[usize], places: &[Point; 4]) -> Point {
    let [a, b, c] = [0, 1, 2].map(|i| places[corners[i]]);
    cross(sub(b, a), sub(c, a))
}

/// The height of a triangle or tetrahedron above its largest side, compared to the edges of a
/// regular one with this side.
fn flatness(corners: &[usize], places: &[Point; 4]) -> f64 {
    let largest = |sizes: [f64; 4]| sizes.into_iter().fold(0.0, f64::max);
    if let [a, b, c] = *corners {
        let edge = |a: usize, b: usize| norm(sub(places[b], places[a]));
        let longest = largest([edge(a, b), edge(b, c), edge(c, a), 0.0]);
        return norm(doubled_area(corners, places)) / longest.powi(2);
    }
    let side = |side: usize| norm(doubled_area(facet_vertices(3, side), places));
    let doubled = largest(std::array::from_fn(side));
    let height = dot(sub(places[3], places[0]), doubled_area(&[0, 1, 2], places)).abs() / doubled;
    height / (2.0 * doubled / 3.0_f64.sqrt()).sqrt()
}

/// The center of the smallest circle around a triangle.
fn center_of_circle([a, b, c]: [usize; 3], places: &[Point; 4]) -> Weights {
    let square = |a: usize, b: usize| {
        let edge = sub(places[b], places[a]);
        dot(edge, edge)
    };
    let [x, y, z] = [square(b, c), square(c, a), square(a, b)];
    // In proportion to the sines of twice the angles. Beyond a right one, the circle around the
    // longest edge is the smallest.
    let mut weights = [0.0; 4];
    weights[a] = x * (y + z - x).max(0.0);
    weights[b] = y * (z + x - y).max(0.0);
    weights[c] = z * (x + y - z).max(0.0);
    let is_blunt = [a, b, c].into_iter().find(|&corner| weights[corner] == 0.0);
    if let Some(corner) = is_blunt {
        let others: Vec<usize> = [a, b, c].into_iter().filter(|&i| i != corner).collect();
        return middle(&others);
    }
    let sum: f64 = weights.iter().sum();
    weights.map(|weight| weight / sum)
}

#[cfg(test)]
mod tests {
    use weakform_mesh::{box_mesh, rectangle_mesh};

    use super::*;

    /// The largest part of the area along the ground that lies between volumes that are
    /// neighbors by a diagonal, for flat blocks of tetrahedra.
    fn area_at_diagonals(height: f64, divide: impl Fn(&Mesh, usize) -> Division) -> f64 {
        let mesh = box_mesh([1.0, 1.0, height], [1, 1, 1]);
        let mut largest = 0.0_f64;
        for cell in 0..mesh.cell_count() {
            let division = divide(&mesh, cell);
            let places = mesh.cell_points(cell);
            let place = |weights: &Weights, i: usize| -> f64 {
                weights.iter().zip(&places).map(|(w, p)| w * p[i]).sum()
            };
            let shares = (0..4).map(|corner| division.share(corner).0);
            assert!((shares.sum::<f64>() - 1.0).abs() < 1e-12);
            for side in 0..4 {
                let own = facet_vertices(3, side).iter();
                let shares = own.map(|&corner| division.share_of_side(side, corner));
                assert!((shares.sum::<f64>() - 1.0).abs() < 1e-12);
            }
            for (edge, [a, b]) in EDGE_VERTICES.into_iter().enumerate() {
                let offset = sub(places[b], places[a]);
                if offset[2] == 0.0 || offset[0] == 0.0 && offset[1] == 0.0 {
                    continue;
                }
                let area = division.face(edge).into_iter().map(|[a, b, c]| {
                    let along = |to: &Weights, i: usize| place(to, i) - place(&a, i);
                    (along(&b, 0) * along(&c, 1) - along(&b, 1) * along(&c, 0)) / 2.0
                });
                largest = largest.max(area.sum::<f64>().abs());
            }
        }
        largest
    }

    #[test]
    fn volumes_in_layers_are_blocks() {
        assert!(area_at_diagonals(1e-4, |_, _| Division::equal(3)) > 0.02);
        let area = area_at_diagonals(1e-4, Division::of_layers);
        assert!(area < 1e-4, "{area}");
        // Blocks that are not flat keep equal parts.
        let mesh = box_mesh([1.0; 3], [1, 1, 1]);
        let shares = (0..4).map(|corner| Division::of_layers(&mesh, 0).share(corner).0);
        assert!(shares.into_iter().all(|share| (share - 0.25).abs() < 1e-12));
    }

    /// How much the balance of a volume misses at most if a flux changes linearly along one
    /// axis, compared to its size.
    fn error_of_balances(mesh: &Mesh, divide: impl Fn(&Mesh, usize) -> Division) -> f64 {
        let dimension = mesh.dimension();
        let count = dimension + 1;
        // For each change along `j` of the flux along `i`.
        let mut balances = vec![[[0.0; 3]; 3]; mesh.vertices().len()];
        let mut sizes = vec![0.0; mesh.vertices().len()];
        let mut add = |vertex: usize, way: Point, area: Point, factor: f64| {
            for (i, row) in balances[vertex].iter_mut().enumerate() {
                for (j, entry) in row.iter_mut().enumerate() {
                    *entry += factor * area[i] * way[j];
                }
            }
        };
        let area_of = |[a, b, c]: [Point; 3]| match dimension {
            2 => [b[1] - a[1], a[0] - b[0], 0.0],
            _ => cross(sub(b, a), sub(c, a)).map(|x| x / 2.0),
        };
        let sum = |parts: Vec<[Weights; 3]>, places: &[Point; 4]| {
            let place = |weights: Weights| {
                let mut place = [0.0; 3];
                for (weight, corner) in weights.iter().zip(places) {
                    (0..3).for_each(|i| place[i] += weight * corner[i]);
                }
                place
            };
            let mut total = [0.0; 3];
            for part in parts {
                let area = area_of(part.map(place));
                (0..3).for_each(|i| total[i] += area[i]);
            }
            total
        };
        for cell in 0..mesh.cell_count() {
            let division = divide(mesh, cell);
            let (places, vertices) = (mesh.cell_points(cell), mesh.cell_vertices(cell));
            for corner in 0..count {
                sizes[vertices[corner]] += division.share(corner).0 * mesh.cell_measure(cell);
            }
            for (edge, [a, b]) in EDGE_VERTICES.into_iter().enumerate() {
                if a.max(b) < count {
                    let way = sub(places[b], places[a]);
                    let mut area = sum(division.face(edge), &places);
                    if dot(area, way) < 0.0 {
                        area = area.map(|x| -x);
                    }
                    add(vertices[a], way, area, 0.5);
                    add(vertices[b], way, area, 0.5);
                }
            }
        }
        for facet in mesh.boundary_facets() {
            let division = divide(mesh, facet.cell);
            let places = mesh.cell_points(facet.cell);
            let own = facet_vertices(dimension, facet.facet);
            let mut middle = [0.0; 3];
            for &corner in own {
                (0..3).for_each(|i| middle[i] += places[corner][i] / own.len() as f64);
            }
            for &corner in own {
                let outwards = sub(middle, places[facet.facet]);
                let mut area = [0.0; 3];
                for part in division.part_of_side(facet.facet, corner) {
                    let part = sum(vec![part], &places);
                    let sign = dot(part, outwards).signum();
                    (0..3).for_each(|i| area[i] += sign * part[i]);
                }
                let vertex = mesh.cell_vertices(facet.cell)[corner];
                let way = sub(middle, places[corner]);
                add(vertex, way, area, division.way_to_middle());
            }
        }
        let mut largest = 0.0_f64;
        for (balance, size) in balances.iter().zip(&sizes) {
            for i in 0..dimension {
                for j in 0..dimension {
                    let expected = if i == j { *size } else { 0.0 };
                    largest = largest.max((balance[i][j] - expected).abs() / size);
                }
            }
        }
        largest
    }

    #[test]
    fn balances_at_surfaces_are_exact_for_linear_fluxes() {
        let bend = |mesh: Mesh| {
            mesh.with_positions(|[x, y, z]| [x + 0.2 * y * (1.0 - x), y + 0.3 * x * z, z + 0.1 * x])
        };
        for mesh in [
            bend(box_mesh([1.0; 3], [3, 3, 3])),
            bend(rectangle_mesh([0.0; 2], [1.0; 2], [3, 3])),
        ] {
            let error = error_of_balances(&mesh, |mesh, _| Division::equal(mesh.dimension()));
            assert!(error < 1e-12, "{error}");
        }
        let flat = rectangle_mesh([0.0; 2], [1.0, 1e-3], [3, 3]);
        let error = error_of_balances(&flat, Division::of_layers);
        assert!(error < 1e-5, "{error}");
    }
}
