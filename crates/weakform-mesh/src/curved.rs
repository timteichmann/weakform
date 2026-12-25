//! Curved sides of cells.
//!
//! Every edge may be bent into a parabola. Cells and facets with bent edges are
//! images of straight ones under a quadratic map, so they follow round parts much
//! more closely than flat facets do.
//!
//! These are the isoparametric cells of second order. Their validity is only checked at some
//! points, not proven by bounds.

use weakform_geometry::hash::HashMap;
use weakform_geometry::vector::{Point, add, cross, dot, norm, scale, sub};

use crate::{EDGE_VERTICES, Mesh, facet_vertices, signed_volume};

/// Barycentric coordinates of a point in a cell or facet. Unused ones are zero.
type Barycentric = [f64; 4];

/// Cells may be compressed locally to this fraction of their straight size.
const LOWEST_COMPRESSION: f64 = 0.2;

/// Bends below this fraction of the length of an edge are due to rounding.
const STRAIGHT: f64 = 1e-9;

/// A rule for triangles that is exact for polynomials of degree 5.
///
/// The usual table, here in closed form.
fn triangle_rule() -> [([f64; 3], f64); 7] {
    let root = 15.0_f64.sqrt();
    let third = 1.0 / 3.0;
    let mut rule = [([third; 3], 9.0 / 40.0); 7];
    for (start, sign) in [(1, -1.0), (4, 1.0)] {
        let side = (6.0 + sign * root) / 21.0;
        for corner in 0..3 {
            let mut point = [side; 3];
            point[corner] = 1.0 - 2.0 * side;
            rule[start + corner] = (point, (155.0 + sign * root) / 1200.0);
        }
    }
    rule
}

/// Barycentric coordinates of evenly spaced points, including corners and sides.
fn lattice(dimension: usize) -> Vec<Barycentric> {
    const STEPS: usize = 4;
    let mut points = Vec::new();
    let limit = |axis: usize| if axis < dimension { STEPS } else { 0 };
    for i in 0..=limit(0) {
        for j in 0..=limit(1) {
            for k in 0..=limit(2) {
                if i + j + k <= STEPS {
                    let rest = STEPS - i - j - k;
                    points.push([rest, i, j, k].map(|n| n as f64 / STEPS as f64));
                }
            }
        }
    }
    points
}

/// Derivatives of the position in a simplex along its reference axes.
///
/// `edges` are pairs of corners with the bend of the edge between them.
fn tangents(
    corners: &[Point],
    edges: &[([usize; 2], Point)],
    position: &[f64],
) -> impl Iterator<Item = Point> {
    (1..corners.len()).map(move |axis| {
        let slope = |corner: usize| match corner {
            0 => -1.0,
            _ => f64::from(u8::from(corner == axis)),
        };
        let straight = sub(corners[axis], corners[0]);
        edges.iter().fold(straight, |sum, &([a, b], bend)| {
            let factor = 4.0 * (position[a] * slope(b) + position[b] * slope(a));
            add(sum, scale(bend, factor))
        })
    })
}

impl Mesh {
    /// The position of a point that is given by the reference coordinates in a cell.
    pub fn position(&self, cell: usize, place: Point) -> Point {
        let corners = self.corners(cell);
        let mut weights = [0.0; 4];
        weights[1..corners.len()].copy_from_slice(&place[..corners.len() - 1]);
        weights[0] = 1.0 - weights[1..].iter().sum::<f64>();
        let parts = corners.iter().zip(weights);
        let straight = parts.fold([0.0; 3], |sum, (&p, l)| add(sum, scale(p, l)));
        let bends = self.cell_bends(cell).into_iter().flatten();
        let edges = EDGE_VERTICES.iter().zip(bends);
        edges.fold(straight, |sum, (&[a, b], bend)| {
            add(sum, scale(bend, 4.0 * weights[a] * weights[b]))
        })
    }

    /// Whether any cell has curved sides.
    pub fn is_curved(&self) -> bool {
        !self.bends.is_empty()
    }

    /// How far the middle of each edge of a cell is away from its chord, or
    /// `None` if all sides of the cell are straight.
    ///
    /// With barycentric coordinates `l`, the cell consists of the points of the
    /// straight one moved by the sum of `4 l[a] l[b] bend` over the edges.
    pub fn cell_bends(&self, cell: usize) -> Option<[Point; 6]> {
        if self.bends.is_empty() {
            return None;
        }
        let edges = self.cell_edges(cell);
        let bends =
            std::array::from_fn(|i| edges.get(i).map_or([0.0; 3], |&edge| self.bends[edge]));
        (bends != [[0.0; 3]; 6]).then_some(bends)
    }

    /// Position and derivative on an edge for a parameter from 0 to 1.
    pub fn edge_curve(&self, edge: usize, t: f64) -> (Point, Point) {
        let [a, b] = self.edges()[edge].map(|vertex| self.vertices()[vertex]);
        let along = sub(b, a);
        let bend = self.bends.get(edge).copied().unwrap_or_default();
        (
            add(add(a, scale(along, t)), scale(bend, 4.0 * t * (1.0 - t))),
            add(along, scale(bend, 4.0 * (1.0 - 2.0 * t))),
        )
    }

    /// The point in the middle of an edge, which is on the surface of round parts.
    pub fn edge_middle(&self, edge: usize) -> Point {
        let [a, b] = self.edges()[edge].map(|vertex| self.vertices()[vertex]);
        let middle = std::array::from_fn(|i| (a[i] + b[i]) / 2.0);
        match self.bends.get(edge) {
            Some(&bend) => add(middle, bend),
            None => middle,
        }
    }

    /// Bends edges, given by their sorted vertices, so that they run through points.
    ///
    /// Edges are bent less, or not at all, where cells would be squeezed too much.
    pub fn bend_edges(&mut self, middles: &HashMap<[usize; 2], Point>) {
        let bends: Vec<Point> = self
            .edges()
            .iter()
            .map(|edge| {
                let [a, b] = edge.map(|vertex| self.vertices()[vertex]);
                let Some(&middle) = middles.get(edge) else {
                    return [0.0; 3];
                };
                let bend = sub(middle, scale(add(a, b), 0.5));
                if norm(bend) > STRAIGHT * norm(sub(b, a)) {
                    bend
                } else {
                    [0.0; 3]
                }
            })
            .collect();
        if bends.iter().all(|&bend| bend == [0.0; 3]) {
            return;
        }
        self.bends = bends;
        self.limit_bends();
    }

    /// Moves all points of a mesh, which may bend its edges.
    ///
    /// # Panics
    /// If the movement inverts a cell.
    pub fn mapped(&self, place: impl Fn(Point) -> Point) -> Mesh {
        let mut mesh = self.clone();
        let edges = self.edges().iter().enumerate();
        let middles = edges.map(|(index, edge)| (*edge, place(self.edge_middle(index))));
        let middles = middles.collect();
        mesh.bends.clear();
        mesh.vertices.iter_mut().for_each(|v| *v = place(*v));
        mesh.check_orientation();
        mesh.bend_edges(&middles);
        mesh
    }

    /// Gives edges that are the same one where the mesh repeats itself the same bend.
    pub(crate) fn share_bends(&mut self) {
        if self.bends.is_empty() {
            return;
        }
        let classes = self.edge_classes();
        for (edge, &class) in classes.iter().enumerate() {
            // The least one suits the cells on both sides.
            if norm(self.bends[edge]) < norm(self.bends[class]) {
                self.bends[class] = self.bends[edge];
            }
        }
        for (edge, &class) in classes.iter().enumerate() {
            self.bends[edge] = self.bends[class];
        }
        self.limit_bends();
    }

    /// Straightens edges where cells would be compressed too much.
    fn limit_bends(&mut self) {
        const ATTEMPTS: usize = 4;
        let classes = self.edge_classes();
        let points = lattice(self.dimension());
        let mut attempts = vec![0; self.edges().len()];
        let mut suspects: Vec<usize> = (0..self.cell_count()).collect();
        loop {
            suspects.retain(|&cell| self.compression(cell, &points) < LOWEST_COMPRESSION);
            if suspects.is_empty() {
                break;
            }
            let mut edges: Vec<usize> = suspects
                .iter()
                .flat_map(|&cell| self.cell_edges(cell).iter().copied())
                .filter(|&edge| self.bends[edge] != [0.0; 3])
                .map(|edge| classes[edge])
                .collect();
            edges.sort_unstable();
            edges.dedup();
            let all = 0..classes.len();
            let edges: Vec<usize> = all
                .filter(|&edge| edges.binary_search(&classes[edge]).is_ok())
                .collect();
            for &edge in &edges {
                attempts[edge] += 1;
                let factor = if attempts[edge] < ATTEMPTS { 0.5 } else { 0.0 };
                self.bends[edge] = scale(self.bends[edge], factor);
            }
            // The other cells at these edges have changed as well.
            suspects = (0..self.cell_count())
                .filter(|&cell| {
                    let mut own = self.cell_edges(cell).iter();
                    own.any(|edge| edges.binary_search(edge).is_ok())
                })
                .collect();
        }
    }

    fn corners(&self, cell: usize) -> Vec<Point> {
        let vertices = self.cell_vertices(cell).iter();
        vertices.map(|&vertex| self.vertices()[vertex]).collect()
    }

    /// The lowest ratio between the local size of a cell and that of the straight
    /// cell at some points.
    fn compression(&self, cell: usize, points: &[Barycentric]) -> f64 {
        let Some(bends) = self.cell_bends(cell) else {
            return 1.0;
        };
        let straight = 6.0 * signed_volume(self.cell_points(cell));
        let determinant = self.determinant(cell, &bends);
        points
            .iter()
            .map(|point| determinant(point) / straight)
            .fold(f64::INFINITY, f64::min)
    }

    /// The local volume of a cell relative to the reference simplex.
    fn determinant(&self, cell: usize, bends: &[Point; 6]) -> impl Fn(&[f64]) -> f64 {
        let edges: Vec<_> = EDGE_VERTICES
            .into_iter()
            .zip(*bends)
            .take(self.cell_edges(cell).len())
            .filter(|(_, bend)| *bend != [0.0; 3])
            .collect();
        let corners = self.corners(cell);
        let mut unused = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        if self.is_surface() {
            let points = self.cell_points(cell);
            unused[2] = sub(points[3], points[0]);
        }
        move |position| {
            let mut columns = unused;
            for (column, tangent) in columns.iter_mut().zip(tangents(&corners, &edges, position)) {
                *column = tangent;
            }
            dot(columns[0], cross(columns[1], columns[2]))
        }
    }

    /// Length, area or volume of a cell.
    pub fn cell_measure(&self, cell: usize) -> f64 {
        let divisor = [1.0, 1.0, 2.0, 6.0][self.dimension()];
        let Some(bends) = self.cell_bends(cell) else {
            return 6.0 * signed_volume(self.cell_points(cell)) / divisor;
        };
        if self.is_surface() {
            let corners = self.corners(cell);
            let edges: Vec<_> = EDGE_VERTICES.into_iter().zip(bends).take(3).collect();
            let parts = triangle_rule().into_iter().map(|(point, weight)| {
                let mut slopes = tangents(&corners, &edges, &point);
                let [a, b] = [slopes.next(), slopes.next()].map(Option::unwrap_or_default);
                weight * norm(cross(a, b))
            });
            return parts.sum::<f64>() / divisor;
        }
        // These rules are exact for the degrees that occur.
        let rule: &[(Barycentric, f64)] = if self.dimension() == 2 {
            const THIRD: f64 = 1.0 / 3.0;
            &[
                ([0.5, 0.5, 0.0, 0.0], THIRD),
                ([0.0, 0.5, 0.5, 0.0], THIRD),
                ([0.5, 0.0, 0.5, 0.0], THIRD),
            ]
        } else {
            const SIDE: f64 = 1.0 / 6.0;
            &[
                ([0.25; 4], -0.8),
                ([0.5, SIDE, SIDE, SIDE], 0.45),
                ([SIDE, 0.5, SIDE, SIDE], 0.45),
                ([SIDE, SIDE, 0.5, SIDE], 0.45),
                ([SIDE, SIDE, SIDE, 0.5], 0.45),
            ]
        };
        let determinant = self.determinant(cell, &bends);
        let terms = rule.iter();
        let sum: f64 = terms
            .map(|(point, weight)| weight * determinant(point))
            .sum();
        sum / divisor
    }

    /// The corners of a facet, and its edges with their bends.
    fn facet_shape(&self, cell: usize, facet: usize) -> (Vec<Point>, Vec<([usize; 2], Point)>) {
        let vertices = facet_vertices(self.dimension(), facet);
        let own = self.cell_vertices(cell);
        let corners = vertices.iter().map(|&v| self.vertices()[own[v]]).collect();
        let place = |vertex: usize| vertices.iter().position(|&v| v == vertex);
        let edges = match self.cell_bends(cell) {
            None => Vec::new(),
            Some(bends) => EDGE_VERTICES
                .into_iter()
                .zip(bends)
                .take(self.cell_edges(cell).len())
                .filter(|(_, bend)| *bend != [0.0; 3])
                .filter_map(|([a, b], bend)| Some(([place(a)?, place(b)?], bend)))
                .collect(),
        };
        (corners, edges)
    }

    /// Area or length of a facet, which is 1 for points.
    pub fn facet_measure(&self, cell: usize, facet: usize) -> f64 {
        let (corners, edges) = self.facet_shape(cell, facet);
        if edges.is_empty() {
            return self.facet_normal(cell, facet).1;
        }
        if self.dimension() == 2 {
            // Three points of a Gauss rule.
            let offset = 0.6_f64.sqrt() / 2.0;
            let rule = [(0.5 - offset, 5.0), (0.5, 8.0), (0.5 + offset, 5.0)];
            let terms = rule.iter().flat_map(|&(t, weight)| {
                tangents(&corners, &edges, &[1.0 - t, t])
                    .map(move |tangent| weight / 18.0 * norm(tangent))
                    .collect::<Vec<_>>()
            });
            return terms.sum();
        }
        let terms = triangle_rule().into_iter().map(|(point, weight)| {
            let sides: Vec<Point> = tangents(&corners, &edges, &point).collect();
            weight / 2.0 * norm(cross(sides[0], sides[1]))
        });
        terms.sum()
    }

    /// Flat pieces that follow a facet closely, each given by its corners.
    pub(crate) fn flat_pieces(&self, cell: usize, facet: usize) -> Vec<Vec<Point>> {
        let (corners, edges) = self.facet_shape(cell, facet);
        if edges.is_empty() {
            return vec![corners];
        }
        let position = |coordinates: [f64; 3]| {
            let corners = corners.iter().zip(coordinates);
            let straight = corners.fold([0.0; 3], |sum, (&p, l)| add(sum, scale(p, l)));
            edges.iter().fold(straight, |sum, &([a, b], bend)| {
                add(sum, scale(bend, 4.0 * coordinates[a] * coordinates[b]))
            })
        };
        if self.dimension() == 2 {
            const PARTS: usize = 16;
            let point = |i: usize| {
                let t = i as f64 / PARTS as f64;
                position([1.0 - t, t, 0.0])
            };
            return (0..PARTS).map(|i| vec![point(i), point(i + 1)]).collect();
        }
        const PARTS: usize = 6;
        let point = |i: usize, j: usize| {
            let [u, v] = [i, j].map(|n| n as f64 / PARTS as f64);
            position([1.0 - u - v, u, v])
        };
        let mut pieces = Vec::with_capacity(PARTS * PARTS);
        for i in 0..PARTS {
            for j in 0..PARTS - i {
                pieces.push(vec![point(i, j), point(i + 1, j), point(i, j + 1)]);
                if i + j + 2 <= PARTS {
                    pieces.push(vec![point(i + 1, j), point(i + 1, j + 1), point(i, j + 1)]);
                }
            }
        }
        pieces
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{box_mesh, rectangle_mesh};

    #[test]
    fn a_bent_triangle_has_the_area_under_the_parabola() {
        // The parabola adds two thirds of its height times its width.
        let mut mesh = rectangle_mesh([0.0; 2], [1.0; 2], [1, 1]);
        let bottom = mesh.boundary("y_min").unwrap();
        let facet = *mesh
            .boundary_facets()
            .iter()
            .find(|facet| facet.boundary == bottom)
            .unwrap();
        let ends = facet_vertices(2, facet.facet).iter();
        let mut edge: Vec<usize> = ends.map(|&v| mesh.cell_vertices(facet.cell)[v]).collect();
        edge.sort_unstable();
        let middles = HashMap::from_iter([([edge[0], edge[1]], [0.5, -0.1, 0.0])]);
        mesh.bend_edges(&middles);
        let area: f64 = (0..2).map(|cell| mesh.cell_measure(cell)).sum();
        assert!((area - 1.0 - 2.0 / 3.0 * 0.1).abs() < 1e-14, "{area}");
        // The length of the parabola y = 0.4 x (x - 1).
        let length = 0.5 * 1.16_f64.sqrt() + 0.4_f64.asinh() / 0.8;
        assert!((mesh.boundary_measure(bottom) - length).abs() < 1e-5);
        // Inwards, so far that the cell would be turned inside out.
        let middles = HashMap::from_iter([([edge[0], edge[1]], [0.5, 0.9, 0.0])]);
        mesh.bend_edges(&middles);
        let points = lattice(2);
        assert!((0..2).all(|cell| mesh.compression(cell, &points) >= LOWEST_COMPRESSION));
    }

    #[test]
    fn bent_edges_inside_a_box_keep_its_volume() {
        let mut mesh = box_mesh([1.0; 3], [2, 2, 2]);
        // Edges at the surface stay where they are.
        let outer: std::collections::HashSet<usize> = mesh
            .boundary_facets()
            .iter()
            .flat_map(|f| facet_vertices(3, f.facet).iter().map(move |&v| (f.cell, v)))
            .map(|(cell, v)| mesh.cell_vertices(cell)[v])
            .collect();
        let middles: HashMap<[usize; 2], Point> = (0..mesh.edges().len())
            .filter(|&edge| mesh.edges()[edge].iter().any(|v| !outer.contains(v)))
            .map(|edge| {
                let shift = [0.02, -0.01, 0.015].map(|x| x * (1.0 + (edge % 3) as f64));
                (mesh.edges()[edge], add(mesh.edge_middle(edge), shift))
            })
            .collect();
        assert!(!middles.is_empty());
        mesh.bend_edges(&middles);
        assert!(mesh.is_curved());
        let volume: f64 = (0..mesh.cell_count()).map(|c| mesh.cell_measure(c)).sum();
        assert!((volume - 1.0).abs() < 1e-14, "{volume}");
    }
}
