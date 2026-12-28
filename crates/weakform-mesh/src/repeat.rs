//! Meshes with boundaries that are moved copies of others.

use weakform_geometry::hash::HashMap;

use crate::{BoundaryId, EDGE_VERTICES, Mesh, NONE, Point, facet_vertices};

/// The cell that continues a mesh beyond a facet on a boundary where it repeats itself.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Link {
    pub cell: usize,
    pub facet: usize,
    /// The corners of that cell that take the places of those in [`facet_vertices`] of
    /// the first one.
    pub corners: [usize; 3],
}

/// Boundaries at which a mesh repeats itself.
#[derive(Clone, Debug, Default)]
pub(crate) struct Repetition {
    pairs: Vec<[BoundaryId; 2]>,
    links: HashMap<(usize, usize), Link>,
}

/// Finds the partner of each point in a second list, whose points are all moved by the
/// same distance.
///
/// Points only match if they are of the same kind. Returns `None` if some have no partner of
/// their own.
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
    // Files often have coordinates in single precision.
    let largest = [first, second].into_iter().flatten();
    let largest = largest.flat_map(|(position, _)| position);
    let largest = largest.fold(0.0f64, |a, x| a.max(x.abs()));
    let tolerance = 1e-6 * length(low, high) + 2.0 * f64::from(f32::EPSILON) * largest;
    // Points in small boxes, of which the adjacent ones have to be searched as well.
    let key = |position: Point, origin: Point| -> [i64; 3] {
        std::array::from_fn(|i| ((position[i] - origin[i]) / (4.0 * tolerance)).round() as i64)
    };
    let mut boxes: HashMap<[i64; 3], Vec<usize>> = HashMap::default();
    for (index, (position, _)) in second.iter().enumerate() {
        let key = key(*position, other_low);
        boxes.entry(key).or_default().push(index);
    }
    // Several points can have the same place, for example on both sides of a crack.
    let mut is_taken = vec![false; second.len()];
    let partner = |&(position, kind): &(Point, usize)| {
        let expected: Point = std::array::from_fn(|i| position[i] - low[i] + other_low[i]);
        let center = key(position, low);
        let steps = (0..27).map(|i| [i % 3 - 1, i / 3 % 3 - 1, i / 9 - 1]);
        let near = steps.filter_map(|step: [i64; 3]| {
            boxes.get(&std::array::from_fn::<i64, 3, _>(|i| center[i] + step[i]))
        });
        let near = near.flatten();
        let near = near.filter(|&&other| second[other].1 == kind && !is_taken[other]);
        let near = near.map(|&other| (length(second[other].0, expected), other));
        let closest = near.min_by(|a, b| a.0.total_cmp(&b.0));
        let (_, other) = closest.filter(|&(distance, _)| distance <= tolerance)?;
        is_taken[other] = true;
        Some(other)
    };
    first.iter().map(partner).collect()
}

/// The representative of all numbers that are connected with one.
pub(crate) fn root(representatives: &mut [usize], mut index: usize) -> usize {
    while representatives[index] != index {
        // Later searches take half the steps.
        representatives[index] = representatives[representatives[index]];
        index = representatives[index];
    }
    index
}

/// The smallest number of all that are connected with each one.
pub fn unite(representatives: &mut [usize], pairs: impl IntoIterator<Item = [usize; 2]>) {
    unite_first(representatives, pairs);
    flatten(representatives);
}

/// Connects numbers, of which some then only refer to their representatives indirectly.
fn unite_first(representatives: &mut [usize], pairs: impl IntoIterator<Item = [usize; 2]>) {
    for pair in pairs {
        let [a, b] = pair.map(|index| root(representatives, index));
        representatives[a.max(b)] = a.min(b);
    }
}

fn flatten(representatives: &mut [usize]) {
    for index in 0..representatives.len() {
        // Smaller ones are final already.
        representatives[index] = representatives[representatives[index]];
    }
}

impl Mesh {
    /// Connects pairs of boundaries that are moved copies of each other, so that the mesh
    /// repeats itself. All refinements of the mesh do the same.
    ///
    /// This sorts the vertices, so that those on a boundary have the same order as their
    /// partners. The order gives edges their direction, which has to be the same on both.
    /// Pairs of boundaries whose facets do not match have no effect.
    pub fn connect(&mut self, pairs: &[[BoundaryId; 2]]) {
        self.repetition = Repetition {
            pairs: pairs.to_vec(),
            links: HashMap::default(),
        };
        if pairs.is_empty() {
            return;
        }
        let mut representatives: Vec<usize> = (0..self.vertices.len()).collect();
        for pair in pairs {
            let Some(partners) = self.partners(*pair) else {
                continue;
            };
            let links = self.links_between(*pair, &partners);
            self.repetition.links.extend(links.into_iter().flatten());
            unite(
                &mut representatives,
                partners.into_iter().map(|(a, b)| [a, b]),
            );
        }
        self.sort_vertices(&representatives);
        self.share_bends();
    }

    /// The cell on the other side of a facet, also where the mesh repeats itself.
    pub fn adjacent(&self, cell: usize, facet: usize) -> Option<usize> {
        let linked = || Some(self.link(cell, facet)?.cell);
        self.neighbor(cell, facet).or_else(linked)
    }

    /// The other side of a facet where the mesh repeats itself.
    pub fn link(&self, cell: usize, facet: usize) -> Option<&Link> {
        self.repetition.links.get(&(cell, facet))
    }

    /// Pairs of cells and their corners that are at the same place where the mesh repeats
    /// itself.
    pub(crate) fn linked_corners(&self) -> impl Iterator<Item = [(usize, usize); 2]> + '_ {
        self.repetition
            .links
            .iter()
            .flat_map(|(&(cell, facet), link)| {
                let corners = facet_vertices(self.dimension, facet).iter();
                let pairs = corners.zip(link.corners);
                pairs.map(move |(&own, other)| [(cell, own), (link.cell, other)])
            })
    }

    /// Whether all facets of both boundaries have partners.
    pub fn is_connected(&self, pair: [BoundaryId; 2]) -> bool {
        let mut facets = self.boundary_facets.iter();
        self.repetition.pairs.contains(&pair)
            && facets.all(|f| !pair.contains(&f.boundary) || self.link(f.cell, f.facet).is_some())
    }

    /// The vertices of a boundary with those that take their place on another one.
    fn partners(&self, pair: [BoundaryId; 2]) -> Option<HashMap<usize, usize>> {
        let points = pair.map(|boundary| {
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
            let points = vertices.iter().map(|&vertex| (self.vertices[vertex], 0));
            (points.collect::<Vec<_>>(), vertices)
        });
        let [(first, own), (second, others)] = &points;
        let partners = match_points(first, second)?.into_iter();
        let partners = partners.map(|partner| others[partner]);
        Some(own.iter().copied().zip(partners).collect())
    }

    /// The links between the facets of two boundaries in both directions, or none if they
    /// do not match.
    fn links_between(
        &self,
        [first, second]: [BoundaryId; 2],
        partners: &HashMap<usize, usize>,
    ) -> Option<Vec<((usize, usize), Link)>> {
        let corners = |facet: usize| facet_vertices(self.dimension, facet);
        let on = |boundary: BoundaryId| {
            let facets = self.boundary_facets.iter();
            facets.filter(move |facet| facet.boundary == boundary)
        };
        let mut others = HashMap::default();
        for facet in on(second) {
            let mut key: Vec<usize> = corners(facet.facet)
                .iter()
                .map(|&corner| self.cells[facet.cell][corner])
                .collect();
            key.sort_unstable();
            others.insert(key, (facet.cell, facet.facet));
        }
        let mut links = Vec::new();
        for facet in on(first) {
            let own = (facet.cell, facet.facet);
            let vertices = corners(own.1).iter().map(|&c| self.cells[own.0][c]);
            let vertices: Vec<usize> = vertices.map(|v| partners[&v]).collect();
            let mut key = vertices.clone();
            key.sort_unstable();
            let other = others.remove(&key)?;
            let (mut there, mut back) = ([NONE; 3], [NONE; 3]);
            for (index, vertex) in vertices.iter().enumerate() {
                let mut places = corners(other.1).iter();
                let place = places.position(|&c| self.cells[other.0][c] == *vertex)?;
                there[index] = corners(other.1)[place];
                back[place] = corners(own.1)[index];
            }
            for (from, (cell, facet), corners) in [(own, other, there), (other, own, back)] {
                let link = Link {
                    cell,
                    facet,
                    corners,
                };
                links.push((from, link));
            }
        }
        others.is_empty().then_some(links)
    }

    pub(crate) fn repetition_is_empty(&self) -> bool {
        self.repetition.links.is_empty()
    }

    /// For each edge, the first of those that are the same one where the mesh repeats
    /// itself.
    pub fn edge_classes(&self) -> Vec<usize> {
        let mut classes: Vec<usize> = (0..self.edges.len()).collect();
        for (&(cell, facet), link) in &self.repetition.links {
            let corners = facet_vertices(self.dimension, facet);
            let edges = EDGE_VERTICES.iter().zip(self.cell_edges(cell));
            let pairs = edges.filter_map(|(ends, &edge)| {
                let mut other = [0; 2];
                for (end, other) in ends.iter().zip(&mut other) {
                    let index = corners.iter().position(|corner| corner == end)?;
                    *other = link.corners[index];
                }
                let is_other = |&[a, b]: &[usize; 2]| [a, b] == other || [b, a] == other;
                let place = EDGE_VERTICES.iter().position(is_other)?;
                Some([edge, self.cell_edges(link.cell)[place]])
            });
            unite_first(&mut classes, pairs);
        }
        flatten(&mut classes);
        classes
    }

    /// The same as [`Mesh::edge_classes`] for vertices.
    pub fn vertex_classes(&self) -> Vec<usize> {
        let mut classes: Vec<usize> = (0..self.vertices.len()).collect();
        let pairs = self.linked_corners();
        unite(
            &mut classes,
            pairs.map(|pair| pair.map(|(cell, corner)| self.cells[cell][corner])),
        );
        classes
    }

    /// Repeats a refined mesh at the same boundaries as the original one.
    pub(crate) fn connect_like(&mut self, original: &Mesh) {
        self.connect(&original.repetition.pairs);
    }

    /// Sorts vertices by their representatives first.
    fn sort_vertices(&mut self, representatives: &[usize]) {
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn points_match_the_closest_ones() {
        // Thin layers at the walls of a long channel.
        let mut heights = vec![0.0];
        heights.extend((0..30).map(|i| 1e-5 * 1.4_f64.powi(i)));
        let points = |x: f64, order: fn(usize) -> usize| -> Vec<(Point, usize)> {
            let places = (0..31).map(|i| ([x, heights[order(i)], 0.0], 0));
            places.collect()
        };
        let partners = match_points(&points(0.0, |i| i), &points(300.0, |i| 30 - i));
        assert_eq!(partners, Some((0..31).rev().collect()));
        // Two points at the same place have different partners.
        let twice = [([0.0; 3], 0), ([0.0; 3], 0), ([1.0, 0.0, 0.0], 0)];
        assert_eq!(match_points(&twice, &twice), Some(vec![0, 1, 2]));
        let other = [twice[0], twice[2], twice[2]];
        assert_eq!(match_points(&twice, &other), None);
    }
}
