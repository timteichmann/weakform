//! Distances from boundaries.
//!
//! A tree of boxes halves the facets at their median.

use crate::{BoundaryId, Mesh, Point, facet_vertices};
use weakform_geometry::vector::{add, cross, dot, norm, scale, sub};

/// A facet, or a part of a curved one.
struct Facet {
    corners: Vec<Point>,
    /// The height of the cell above the facet.
    height: f64,
}

/// Finds the facet of some boundaries that is closest to a position.
pub struct NearestFacet {
    facets: Vec<Facet>,
    /// A binary tree. Children always follow their parent.
    nodes: Vec<Node>,
}

struct Node {
    low: Point,
    high: Point,
    content: Content,
}

enum Content {
    Facets(std::ops::Range<usize>),
    Children(usize, usize),
}

/// Facets per leaf of the tree.
const LEAF_SIZE: usize = 4;

impl NearestFacet {
    /// Returns `None` if the boundaries are empty.
    pub fn new(mesh: &Mesh, boundaries: &[BoundaryId]) -> Option<Self> {
        let selected = mesh.boundary_facets().iter();
        let selected = selected.filter(|facet| boundaries.contains(&facet.boundary));
        Self::among(mesh, selected.map(|facet| (facet.cell, facet.facet)))
    }

    /// The same for some facets, each given by a cell and its place in it.
    pub fn among(mesh: &Mesh, facets: impl Iterator<Item = (usize, usize)>) -> Option<Self> {
        let facets: Vec<Facet> = facets
            .flat_map(|(cell, facet)| {
                let height = mesh.height_above(cell, facet);
                let pieces = mesh.flat_pieces(cell, facet).into_iter();
                pieces.map(move |corners| Facet { corners, height })
            })
            .collect();
        if facets.is_empty() {
            return None;
        }
        let mut result = NearestFacet {
            nodes: Vec::new(),
            facets,
        };
        result.build(0..result.facets.len());
        Some(result)
    }

    fn build(&mut self, range: std::ops::Range<usize>) -> usize {
        let (mut low, mut high) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for corner in self.facets[range.clone()].iter().flat_map(|f| &f.corners) {
            for axis in 0..3 {
                low[axis] = low[axis].min(corner[axis]);
                high[axis] = high[axis].max(corner[axis]);
            }
        }
        let index = self.nodes.len();
        self.nodes.push(Node {
            low,
            high,
            content: Content::Facets(range.clone()),
        });
        if range.len() > LEAF_SIZE {
            let axis = (0..3)
                .max_by(|&a, &b| (high[a] - low[a]).total_cmp(&(high[b] - low[b])))
                .expect("there are three axes");
            let half = range.len() / 2;
            let key = |facet: &Facet| facet.corners.iter().map(|c| c[axis]).sum::<f64>();
            self.facets[range.clone()]
                .select_nth_unstable_by(half, |a, b| key(a).total_cmp(&key(b)));
            let middle = range.start + half;
            let first = self.build(range.start..middle);
            let second = self.build(middle..range.end);
            self.nodes[index].content = Content::Children(first, second);
        }
        index
    }

    /// The distance to the closest facet and the height of the cell above that facet.
    pub fn find(&self, position: Point) -> (f64, f64) {
        let mut best = (f64::INFINITY, 0.0);
        let mut stack = vec![0];
        while let Some(index) = stack.pop() {
            let node = &self.nodes[index];
            if self.box_distance(index, position) >= best.0 {
                continue;
            }
            match &node.content {
                Content::Facets(range) => {
                    for facet in &self.facets[range.clone()] {
                        let distance = facet_distance(&facet.corners, position);
                        if distance < best.0 {
                            best = (distance, facet.height);
                        }
                    }
                }
                &Content::Children(first, second) => {
                    // The closer one is examined first and often rules out the other.
                    let distance = |child| self.box_distance(child, position);
                    if distance(first) < distance(second) {
                        stack.extend([second, first]);
                    } else {
                        stack.extend([first, second]);
                    }
                }
            }
        }
        best
    }

    fn box_distance(&self, node: usize, position: Point) -> f64 {
        let Node { low, high, .. } = &self.nodes[node];
        norm(std::array::from_fn(|i| {
            (low[i] - position[i]).max(position[i] - high[i]).max(0.0)
        }))
    }
}

impl Mesh {
    /// The height of a cell above one of its facets.
    pub fn height_above(&self, cell: usize, facet: usize) -> f64 {
        let vertices = self.cell_vertices(cell);
        let position = |local: usize| self.vertices()[vertices[local]];
        let corner = position(facet_vertices(self.dimension(), facet)[0]);
        let (normal, _) = self.facet_normal(cell, facet);
        dot(sub(corner, position(facet)), normal).abs()
    }
}

fn facet_distance(corners: &[Point], position: Point) -> f64 {
    let segment = |a: Point, b: Point| {
        let (along, offset) = (sub(b, a), sub(position, a));
        let fraction = (dot(offset, along) / dot(along, along)).clamp(0.0, 1.0);
        norm(sub(position, add(a, scale(along, fraction))))
    };
    match *corners {
        [a] => norm(sub(position, a)),
        [a, b] => segment(a, b),
        [a, b, c] => {
            let normal = cross(sub(b, a), sub(c, a));
            let is_inside = [(a, b), (b, c), (c, a)].iter().all(|&(start, end)| {
                dot(cross(sub(end, start), sub(position, start)), normal) >= 0.0
            });
            if is_inside {
                dot(sub(position, a), normal).abs() / norm(normal)
            } else {
                segment(a, b).min(segment(b, c)).min(segment(c, a))
            }
        }
        _ => unreachable!("facets have one to three corners"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{box_mesh, rectangle_mesh};

    #[test]
    fn distances_in_a_box() {
        let mesh = box_mesh([1.0, 2.0, 1.0], [5, 8, 4]);
        let walls = ["x_min", "z_max"].map(|name| mesh.boundary(name).unwrap());
        let nearest = NearestFacet::new(&mesh, &walls).unwrap();
        for [x, y, z] in [[0.3, 0.7, 0.2], [0.9, 1.9, 0.6], [0.0, 1.0, 0.5]] {
            let (distance, height) = nearest.find([x, y, z]);
            assert!((distance - x.min(1.0 - z)).abs() < 1e-14);
            let expected = if x < 1.0 - z { 0.2 } else { 0.25 };
            assert!((height - expected).abs() < 1e-14);
        }
        // Outside of the box, corners and edges are closest.
        let (distance, _) = nearest.find([-3.0, 6.0, 0.5]);
        assert!((distance - 5.0).abs() < 1e-14);
    }

    #[test]
    fn no_facets_no_distance() {
        let mesh = rectangle_mesh([0.0; 2], [1.0; 2], [2, 2]);
        assert!(NearestFacet::new(&mesh, &[]).is_none());
    }
}
