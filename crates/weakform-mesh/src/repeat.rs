//! Meshes with boundaries that are moved copies of others.

use std::collections::HashMap;

use crate::{BoundaryId, Mesh, Point, facet_vertices};

/// Finds the partner of each point in a second list, whose points are all moved by the
/// same distance.
///
/// Points only match if they are of the same kind. Returns `None` if some have no partner.
pub fn match_points(first: &[(Point, usize)], second: &[(Point, usize)]) -> Option<Vec<usize>> {
    if first.len() != second.len() {
        return None;
    }
    let corner = |points: &[(Point, usize)], pick: fn(f64, f64) -> f64, start: f64| -> Point {
        let positions = points.iter().map(|(position, _)| *position);
        positions.fold([start; 3], |a, b| std::array::from_fn(|i| pick(a[i], b[i])))
    };
    let [low, other_low] = [first, second].map(|n| corner(n, f64::min, f64::INFINITY));
    let high = corner(first, f64::max, f64::NEG_INFINITY);
    let length = |a: Point, b: Point| (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt();
    let tolerance = 1e-6 * length(low, high).max(length(low, other_low));
    // Points in small boxes, of which the adjacent ones have to be searched as well.
    let key = |position: Point, origin: Point| -> [i64; 3] {
        std::array::from_fn(|i| ((position[i] - origin[i]) / (4.0 * tolerance)).round() as i64)
    };
    let mut boxes: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
    for (index, (position, _)) in second.iter().enumerate() {
        let key = key(*position, other_low);
        boxes.entry(key).or_default().push(index);
    }
    let partner = |&(position, kind): &(Point, usize)| {
        let expected: Point = std::array::from_fn(|i| position[i] - low[i] + other_low[i]);
        let center = key(position, low);
        let steps = (0..27).map(|i| [i % 3 - 1, i / 3 % 3 - 1, i / 9 - 1]);
        let near = steps.filter_map(|step: [i64; 3]| {
            boxes.get(&std::array::from_fn::<i64, 3, _>(|i| center[i] + step[i]))
        });
        near.flatten().copied().find(|&other| {
            let (place, other_kind) = second[other];
            kind == other_kind && length(place, expected) <= tolerance
        })
    };
    first.iter().map(partner).collect()
}

/// The smallest number of all that are connected with each one.
pub fn unite(representatives: &mut [usize], pairs: impl IntoIterator<Item = [usize; 2]>) {
    let find = |representatives: &[usize], mut index: usize| {
        while representatives[index] != index {
            index = representatives[index];
        }
        index
    };
    for pair in pairs {
        let [a, b] = pair.map(|index| find(representatives, index));
        representatives[a.max(b)] = a.min(b);
    }
    for index in 0..representatives.len() {
        // Smaller ones are final already.
        representatives[index] = representatives[representatives[index]];
    }
}

impl Mesh {
    /// Sorts the vertices so that those on a boundary have the same order as their
    /// partners on its moved copy.
    ///
    /// The order gives edges their direction, which has to be the same on both. Pairs of
    /// boundaries that do not match have no effect.
    pub fn align(&mut self, pairs: &[[BoundaryId; 2]]) {
        let mut representatives: Vec<usize> = (0..self.vertices.len()).collect();
        for pair in pairs {
            let [first, second] = pair.map(|boundary| {
                let mut vertices = Vec::new();
                for facet in &self.boundary_facets {
                    if facet.boundary == boundary {
                        let corners = facet_vertices(self.dimension, facet.facet).iter();
                        let cell = &self.cells[facet.cell];
                        vertices.extend(corners.map(|&corner| cell[corner]));
                    }
                }
                vertices.sort_unstable();
                vertices.dedup();
                vertices
            });
            let points = [&first, &second].map(|vertices| {
                let points = vertices.iter().map(|&vertex| (self.vertices[vertex], 0));
                points.collect::<Vec<_>>()
            });
            if let Some(partners) = match_points(&points[0], &points[1]) {
                let partners = partners.into_iter().map(|partner| second[partner]);
                let pairs = first.iter().zip(partners).map(|(&a, b)| [a, b]);
                unite(&mut representatives, pairs);
            }
        }
        // Partners follow each other in the same direction everywhere. The factors avoid
        // that two of them are at the same height.
        const DIRECTION: Point = [1.0, 0.618_033_988, 0.367_879_441];
        let height = |vertex: usize| -> f64 {
            let position = self.vertices[vertex].iter().zip(DIRECTION);
            position.map(|(x, factor)| x * factor).sum()
        };
        let mut order: Vec<usize> = (0..self.vertices.len()).collect();
        order.sort_by(|&a, &b| {
            let classes = representatives[a].cmp(&representatives[b]);
            classes.then_with(|| height(a).total_cmp(&height(b)))
        });
        let mut places = vec![0; order.len()];
        for (place, &vertex) in order.iter().enumerate() {
            places[vertex] = place;
        }
        self.vertices = order.iter().map(|&vertex| self.vertices[vertex]).collect();
        // Unused entries stay as they are.
        let moved = |vertex: &mut usize| *vertex = places.get(*vertex).copied().unwrap_or(*vertex);
        self.cells.iter_mut().flatten().for_each(moved);
        self.edges.iter_mut().flatten().for_each(moved);
        self.edges.iter_mut().for_each(|edge| edge.sort_unstable());
        self.triangles.iter_mut().flatten().for_each(moved);
        if self.dimension == 3 {
            self.triangles.iter_mut().for_each(|t| t.sort_unstable());
        }
    }
}
