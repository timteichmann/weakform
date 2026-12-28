//! Surfaces of bodies that touch at places which change with their displacement.
//!
//! From each quadrature point of the first surface, a ray along the normal finds the point
//! of the other surface that it meets, both in their current shape. Terms at such points can
//! use the fields on both sides like those at an interface. What acts on both bodies is
//! integrated over the same points, so that forces are in balance.

use std::collections::{BTreeSet, HashMap};
use std::sync::Arc;

use weakform_geometry::vector::{add, cross, distance, dot, norm, scale, sub};
use weakform_kernels::map;
use weakform_mesh::{DomainId, Point, facet_vertices};
use weakform_symbolic::Slot;

use crate::assembly::{Kernel, Piece, Rules, Side, Touch, TouchingPoint};
use crate::basis::{Tables, reference_nodes};
use crate::turning::Turning;
use crate::{Field, Problem, Region, State};

/// The cells that meet each cell.
pub(crate) type Meetings = HashMap<usize, BTreeSet<usize>>;

/// Two surfaces that may touch.
#[derive(Clone)]
pub(crate) struct Meeting {
    pub(crate) way: Way,
    /// Cells with the index of their facet, for both surfaces. Integrals are taken over
    /// the first one.
    pub(crate) sides: [Vec<(usize, usize)>; 2],
}

/// What tells which places belong together.
#[derive(Clone)]
pub(crate) enum Way {
    /// The current shape of both bodies.
    Displacement(Field),
    /// A rotation around a point.
    Turning(Box<Turning>),
    /// Cells at the same place, which never move.
    Overlap(Arc<Vec<Piece>>),
}

/// How deep a surface may get into the other one, compared to the size of its facets.
const DEEPEST: f64 = 4.0;
/// Greatest distance at which surfaces belong together in the same measure.
const FARTHEST: f64 = 1.0;
/// Rays that miss a facet by less than this fraction of it still hit it, so that none
/// passes between two of them.
const MARGIN: f64 = 1e-6;
/// Cosine of the angle between the ray and the normal of a facet above which bodies can
/// touch there.
const LEAST_FACING: f64 = 0.5;
/// Facets in the smallest boxes.
const FACETS_PER_BOX: usize = 4;

/// A facet in its current shape.
struct Target {
    cell: usize,
    facet: usize,
    /// The corners, followed by the middles of the edges between the first and second, the
    /// second and third, and the third and first corner.
    nodes: Vec<Point>,
    /// A direction from the facet into its cell.
    inwards: Point,
}

/// Boxes around the facets, each with two smaller ones inside.
struct Tree {
    targets: Vec<(Bounds, Target)>,
    boxes: Vec<Area>,
}

struct Area {
    bounds: Bounds,
    content: Content,
}

/// A box with edges along the axes.
#[derive(Clone, Copy)]
struct Bounds {
    low: Point,
    high: Point,
}

enum Content {
    Targets(std::ops::Range<usize>),
    /// The indices of two boxes.
    Areas([usize; 2]),
}

/// Where a ray meets a facet.
struct Hit {
    distance: f64,
    cell: usize,
    facet: usize,
    /// The place in the reference cell.
    reference: Point,
}

impl Target {
    /// The position and the tangents at a place of the reference facet.
    fn at(&self, [s, t]: [f64; 2]) -> [Point; 3] {
        let combine = |factors: &[f64]| {
            let parts = self.nodes.iter().zip(factors);
            parts.fold([0.0; 3], |sum, (&node, &factor)| {
                add(sum, scale(node, factor))
            })
        };
        if self.nodes.len() == 3 {
            // The ends of a curve and its middle.
            let r = 1.0 - s;
            return [
                combine(&[r * (r - s), s * (s - r), 4.0 * r * s]),
                combine(&[1.0 - 4.0 * r, 4.0 * s - 1.0, 4.0 * (r - s)]),
                [0.0, 0.0, 1.0],
            ];
        }
        let r = 1.0 - s - t;
        let corner = |x: f64| x * (2.0 * x - 1.0);
        let slope = |x: f64| 4.0 * x - 1.0;
        [
            combine(&[
                corner(r),
                corner(s),
                corner(t),
                4.0 * r * s,
                4.0 * s * t,
                4.0 * t * r,
            ]),
            combine(&[-slope(r), slope(s), 0.0, 4.0 * (r - s), 4.0 * t, -4.0 * t]),
            combine(&[-slope(r), 0.0, slope(t), -4.0 * s, 4.0 * s, 4.0 * (r - t)]),
        ]
    }

    /// The distance along the ray and the place on the reference facet where it hits.
    fn meet(&self, start: Point, direction: Point) -> Option<(f64, [f64; 2])> {
        const ITERATIONS: usize = 20;
        let is_curve = self.nodes.len() == 3;
        let mut place = if is_curve { [0.5, 0.0] } else { [1.0 / 3.0; 2] };
        // Newton's method for the way that remains.
        for _ in 0..ITERATIONS {
            let [position, first, second] = self.at(place);
            let normal = cross(first, second);
            let through = dot(normal, direction);
            let way = sub(position, start);
            if through.abs() <= 1e-12 * dot(normal, normal).sqrt() {
                return None;
            }
            let along = dot(way, normal) / through;
            let rest = sub(scale(direction, along), way);
            let square = dot(normal, normal);
            let change = [
                dot(cross(rest, second), normal) / square,
                dot(cross(first, rest), normal) / square,
            ];
            // Far outside, the shape says nothing about the facet.
            place = [0, 1].map(|i| (place[i] + change[i]).clamp(-1.0, 2.0));
            if change[0].abs() + change[1].abs() < 1e-10 {
                let third = 1.0 - place[0] - if is_curve { 0.0 } else { place[1] };
                let is_inside = |x: f64| x >= -MARGIN;
                if !(is_inside(place[0]) && is_inside(third) && (is_curve || is_inside(place[1]))) {
                    return None;
                }
                // The facet has to look against the ray.
                let steepness = through / norm(normal);
                let is_facing =
                    steepness.abs() > LEAST_FACING && steepness * dot(normal, self.inwards) > 0.0;
                return is_facing.then_some((along, place));
            }
        }
        None
    }

    /// The smallest and largest coordinates.
    fn bounds(&self) -> Bounds {
        // A curved facet lies between the control points of its Bézier form. For an edge,
        // that is the middle moved outwards by the same distance again.
        let count = if self.nodes.len() == 3 { 2 } else { 3 };
        let (corners, middles) = self.nodes.split_at(count);
        let mut bounds = Bounds::NONE;
        for (i, &corner) in corners.iter().enumerate() {
            bounds.include([corner; 2]);
            if let Some(&middle) = middles.get(i) {
                let straight = scale(add(corner, corners[(i + 1) % count]), 0.5);
                bounds.include([sub(scale(middle, 2.0), straight); 2]);
            }
        }
        // Rays that miss a facet by little still hit it.
        let margin = 2.0 * MARGIN * distance(bounds.low, bounds.high);
        bounds.low = bounds.low.map(|x| x - margin);
        bounds.high = bounds.high.map(|x| x + margin);
        bounds
    }
}

impl Bounds {
    const NONE: Bounds = Bounds {
        low: [f64::INFINITY; 3],
        high: [f64::NEG_INFINITY; 3],
    };

    fn include(&mut self, [low, high]: [Point; 2]) {
        for i in 0..3 {
            self.low[i] = self.low[i].min(low[i]);
            self.high[i] = self.high[i].max(high[i]);
        }
    }

    /// The smallest distance along a ray inside of the box, also behind its start, out of
    /// those between `first` and `last`.
    fn nearest(&self, start: Point, direction: Point, [first, last]: [f64; 2]) -> Option<f64> {
        let (mut first, mut last) = (first, last);
        for i in 0..3 {
            if direction[i].abs() < 1e-300 {
                if start[i] < self.low[i] || start[i] > self.high[i] {
                    return None;
                }
                continue;
            }
            let ends = [self.low[i], self.high[i]].map(|x| (x - start[i]) / direction[i]);
            first = first.max(ends[0].min(ends[1]));
            last = last.min(ends[0].max(ends[1]));
        }
        (first <= last).then(|| first.max(-last).max(0.0))
    }
}

impl Tree {
    fn new(targets: Vec<Target>) -> Self {
        let targets = targets.into_iter().map(|target| (target.bounds(), target));
        let mut tree = Tree {
            targets: targets.collect(),
            boxes: Vec::new(),
        };
        if !tree.targets.is_empty() {
            tree.divide(0..tree.targets.len());
        }
        tree
    }

    /// Creates the box around some facets with everything inside, and returns its index.
    fn divide(&mut self, range: std::ops::Range<usize>) -> usize {
        let targets = &mut self.targets[range.clone()];
        let mut bounds = Bounds::NONE;
        for (own, _) in &*targets {
            bounds.include([own.low, own.high]);
        }
        let index = self.boxes.len();
        self.boxes.push(Area {
            bounds,
            content: Content::Targets(range.clone()),
        });
        if range.len() > FACETS_PER_BOX {
            let extent = |axis: &usize| bounds.high[*axis] - bounds.low[*axis];
            let axis = (0..3).max_by(|a, b| extent(a).total_cmp(&extent(b)));
            let axis = axis.expect("there are axes");
            let middle_of = |(bounds, _): &(Bounds, Target)| bounds.low[axis] + bounds.high[axis];
            targets.sort_by(|a, b| middle_of(a).total_cmp(&middle_of(b)));
            let middle = range.start + range.len() / 2;
            let parts = [
                self.divide(range.start..middle),
                self.divide(middle..range.end),
            ];
            self.boxes[index].content = Content::Areas(parts);
        }
        index
    }

    /// The closest facet that a ray hits, also behind its start.
    fn meet(
        &self,
        dimension: usize,
        start: Point,
        direction: Point,
        [behind, ahead]: [f64; 2],
    ) -> Option<Hit> {
        let mut best: Option<Hit> = None;
        if self.boxes.is_empty() {
            return best;
        }
        let reach = [-behind, ahead];
        let nearest = |bounds: &Bounds| bounds.nearest(start, direction, reach);
        let mut waiting: Vec<(f64, usize)> = Vec::new();
        waiting.extend(nearest(&self.boxes[0].bounds).map(|distance| (distance, 0)));
        while let Some((distance, index)) = waiting.pop() {
            let is_farther = |hit: &Hit, distance: f64| distance >= hit.distance.abs();
            if best.as_ref().is_some_and(|hit| is_farther(hit, distance)) {
                continue;
            }
            match &self.boxes[index].content {
                Content::Areas(parts) => {
                    let near = parts.map(|part| {
                        nearest(&self.boxes[part].bounds).map(|distance| (distance, part))
                    });
                    // The nearer one comes first, since its hits may exclude the other one.
                    let is_first_nearer = matches!(near, [Some(a), Some(b)] if a.0 < b.0);
                    let [a, b] = near;
                    let order = if is_first_nearer { [b, a] } else { [a, b] };
                    waiting.extend(order.into_iter().flatten());
                }
                Content::Targets(range) => {
                    for (bounds, target) in &self.targets[range.clone()] {
                        let Some(least) = nearest(bounds) else {
                            continue;
                        };
                        if best.as_ref().is_some_and(|hit| is_farther(hit, least)) {
                            continue;
                        }
                        let Some((distance, place)) = target.meet(start, direction) else {
                            continue;
                        };
                        let is_close = distance >= -behind && distance <= ahead;
                        let is_best = |hit: &Hit| distance.abs() < hit.distance.abs();
                        if is_close && best.as_ref().is_none_or(is_best) {
                            best = Some(Hit {
                                distance,
                                cell: target.cell,
                                facet: target.facet,
                                reference: on_facet(dimension, target.facet, place),
                            });
                        }
                    }
                }
            }
        }
        best
    }
}

/// The place in the reference cell of a place on one of its facets.
fn on_facet(dimension: usize, facet: usize, place: [f64; 2]) -> Point {
    let corners = reference_nodes(dimension);
    let vertices = facet_vertices(dimension, facet);
    let origin = corners[vertices[0]];
    let others = vertices[1..].iter().zip(place);
    others.fold(origin, |sum, (&vertex, factor)| {
        add(sum, scale(sub(corners[vertex], origin), factor))
    })
}

impl Problem {
    /// Lets the surfaces of two bodies meet wherever their displacement takes them.
    ///
    /// Returns the number of the meeting for [`Region::Meeting`]. The surface with the smaller
    /// facets becomes the first one. Otherwise, facets of the other one could get through
    /// between its quadrature points, and edges would be found less exactly. Each surface consists of regions of boundaries that belong to a single
    /// domain. Points belong together along the current normal of the surface that they are
    /// seen from.
    ///
    /// # Panics
    /// If the displacement does not have a component for each axis or can jump everywhere.
    pub fn add_meeting(&mut self, displacement: Field, sides: [&[Region]; 2]) -> usize {
        assert_eq!(displacement.components(), self.mesh.dimension());
        assert!(self.data(displacement).element.is_nodal());
        let mut sides = self.facets_of(sides);
        let areas = [0, 1].map(|side| self.area(&sides[side]));
        let sizes = [0, 1].map(|side| areas[side] / sides[side].len() as f64);
        let is_similar = (sizes[0] - sizes[1]).abs() < 0.01 * sizes[0];
        if (is_similar && areas[0] > areas[1]) || (!is_similar && sizes[0] > sizes[1]) {
            sides.swap(0, 1);
        }
        self.meetings.push(Meeting {
            way: Way::Displacement(displacement),
            sides,
        });
        self.meetings.len() - 1
    }

    /// The cells at some boundaries, with the index of their facet.
    pub(crate) fn facets_of(&self, sides: [&[Region]; 2]) -> [Vec<(usize, usize)>; 2] {
        sides.map(|regions| {
            let pieces = regions
                .iter()
                .flat_map(|&region| self.pieces(region, false, None));
            let facets = pieces.map(|piece| (piece.cell, piece.facet.expect("on a boundary")));
            facets.collect()
        })
    }

    /// The size of some facets, which are cells with the index of a facet each.
    fn area(&self, facets: &[(usize, usize)]) -> f64 {
        let vertices = self.mesh.vertices();
        let size = |&(cell, facet): &(usize, usize)| {
            let corners = facet_vertices(self.mesh.dimension(), facet);
            let at = |i: usize| vertices[self.mesh.cell_vertices(cell)[corners[i]]];
            match corners.len() {
                2 => distance(at(0), at(1)),
                _ => 0.5 * norm(cross(sub(at(1), at(0)), sub(at(2), at(0)))),
            }
        };
        facets.iter().map(size).sum()
    }

    /// The domain of the surface that a region of a meeting is.
    ///
    /// # Panics
    /// If the surface is empty.
    pub fn meeting_domain(&self, index: usize, side: usize) -> DomainId {
        let (cell, _) = self.meetings[index].sides[side][0];
        self.mesh.cell_domain(cell)
    }

    /// The displacement and its gradient at a point that is already set in `side`.
    fn shift(&self, side: &Side, displacement: Field, state: &State) -> (Point, [Point; 3]) {
        let layout = self.layout();
        let value = |slot: Slot| self.evaluate_slot(&layout, side, slot, state);
        let mut shift = [0.0; 3];
        let mut gradient = [[0.0; 3]; 3];
        for i in 0..self.mesh.dimension() {
            shift[i] = value(displacement.value_slot(i));
            for (j, slope) in gradient[i][..self.mesh.dimension()].iter_mut().enumerate() {
                *slope = value(displacement.derivative_slot(i, j));
            }
        }
        (shift, gradient)
    }

    fn target(&self, displacement: Field, state: &State, (cell, facet): (usize, usize)) -> Target {
        let dimension = self.mesh.dimension();
        let mut side = self.side(cell);
        let mut place = |reference: Point| {
            let tables = Tables::reference(dimension, reference);
            let (position, geometry) = side.shape.at(reference, &tables);
            let tables = geometry.physical_tables(&tables);
            side.set_tables(tables);
            add(position, self.shift(&side, displacement, state).0)
        };
        let corners = reference_nodes(dimension);
        let vertices = facet_vertices(dimension, facet);
        let mut nodes: Vec<Point> = vertices.iter().map(|&v| place(corners[v])).collect();
        let count = if dimension == 2 { 1 } else { vertices.len() };
        for i in 0..count {
            let ends = [vertices[i], vertices[(i + 1) % vertices.len()]].map(|v| corners[v]);
            nodes.push(place(scale(add(ends[0], ends[1]), 0.5)));
        }
        // The vertex opposite of the facet has its number.
        let inwards = sub(place(corners[facet]), nodes[0]);
        Target {
            cell,
            facet,
            nodes,
            inwards,
        }
    }

    /// The points where two surfaces meet, as pieces of the first or second body.
    pub(crate) fn meeting_pieces(
        &self,
        index: usize,
        state: &State,
        rules: &Rules,
    ) -> Arc<Vec<Piece>> {
        /// Facets that a thread processes at a time.
        const PART: usize = 8;
        let meeting = &self.meetings[index];
        let dimension = self.mesh.dimension();
        let displacement = match &meeting.way {
            Way::Displacement(displacement) => *displacement,
            Way::Turning(turning) => return self.turning_pieces(turning, &meeting.sides, state),
            Way::Overlap(pieces) => return pieces.clone(),
        };
        let others = &meeting.sides[1];
        let targets = map(others.len().div_ceil(PART), |part| {
            let facets = others[part * PART..].iter().take(PART);
            let targets = facets.map(|&facet| self.target(displacement, state, facet));
            targets.collect::<Vec<_>>()
        });
        let tree = Tree::new(targets.into_iter().flatten().collect());
        let facets = &meeting.sides[0];
        let pieces = map(facets.len().div_ceil(PART), |part| {
            let mut pieces = Vec::new();
            for &(cell, facet) in facets[part * PART..].iter().take(PART) {
                let piece = Piece {
                    cell,
                    facet: Some(facet),
                    neighbor: None,
                    touch: None,
                };
                let own = self.target(displacement, state, (cell, facet));
                let size = distance(own.nodes[0], own.nodes[1]);
                let reach = [DEEPEST * size, FARTHEST * size];
                let mut point = 0;
                let mut hits: Vec<(usize, TouchingPoint)> = Vec::new();
                let mut place = self.side(cell);
                self.visit_points(
                    &piece,
                    false,
                    rules,
                    &mut place,
                    &mut None,
                    |_, at, own, _| {
                        let (shift, gradient) = self.shift(own, displacement, state);
                        let start = add(at.position, shift);
                        // The normal turns with the inverse of the deformation, up to a factor.
                        let rows: [Point; 3] = std::array::from_fn(|i| {
                            let mut row = gradient[i];
                            row[i] += 1.0;
                            row
                        });
                        let cofactors = [
                            cross(rows[1], rows[2]),
                            cross(rows[2], rows[0]),
                            cross(rows[0], rows[1]),
                        ];
                        let normal = cofactors.map(|row| dot(row, at.normal));
                        let normal = scale(normal, dot(normal, normal).sqrt().recip());
                        if let Some(hit) = tree.meet(dimension, start, normal, reach) {
                            let touching = TouchingPoint {
                                index: point,
                                place: hit.reference,
                                facet: hit.facet,
                            };
                            hits.push((hit.cell, touching));
                        }
                        point += 1;
                    },
                );
                hits.sort_unstable_by_key(|(other, point)| (*other, point.index));
                for hits in hits.chunk_by(|a, b| a.0 == b.0) {
                    pieces.push(Piece {
                        neighbor: Some(hits[0].0),
                        touch: Some(Touch {
                            points: hits.iter().map(|&(_, hit)| hit).collect(),
                            own: None,
                            seam: None,
                            is_opposite: false,
                        }),
                        ..piece
                    });
                }
            }
            pieces
        });
        Arc::new(pieces.concat())
    }

    /// The cells that lie at the same place as others, for the terms of some kernels.
    pub(crate) fn overlapping_cells(&self, kernels: &[Kernel]) -> Meetings {
        let mut result = Meetings::new();
        let used: BTreeSet<usize> = kernels.iter().filter_map(|k| k.region.meeting()).collect();
        for index in used {
            let Way::Overlap(pieces) = &self.meetings[index].way else {
                continue;
            };
            for piece in &**pieces {
                let other = piece.neighbor.expect("pieces have both sides");
                result.entry(piece.cell).or_default().insert(other);
                result.entry(other).or_default().insert(piece.cell);
            }
        }
        result
    }

    /// Adds the cells that meet in a state to those that are known.
    ///
    /// Returns whether there were new ones. Those around them are added as well then,
    /// since they are likely to follow.
    pub(crate) fn find_meetings(
        &self,
        regions: &[Region],
        state: &State,
        known: &mut Meetings,
    ) -> bool {
        let mut current: BTreeSet<[usize; 2]> = BTreeSet::new();
        let meetings: BTreeSet<usize> = regions.iter().filter_map(Region::meeting).collect();
        for index in meetings {
            // The same points as in the assembly, so that it finds all couplings.
            let rules = self.assembly_rules(Region::Meeting(index, 0));
            for piece in self.meeting_pieces(index, state, &rules).iter() {
                let other = piece.neighbor.expect("pieces meet something");
                current.extend([[piece.cell, other], [other, piece.cell]]);
            }
        }
        let is_known = |[a, b]: &[usize; 2]| known.get(a).is_some_and(|others| others.contains(b));
        if current.iter().all(is_known) {
            return false;
        }
        known.clear();
        let mut around: HashMap<usize, Vec<usize>> = HashMap::new();
        for meeting in &self.meetings {
            for &(cell, facet) in meeting.sides.iter().flatten() {
                for &local in facet_vertices(self.mesh.dimension(), facet) {
                    let vertex = self.mesh.cell_vertices(cell)[local];
                    around.entry(vertex).or_default().push(cell);
                }
            }
        }
        for [a, b] in current {
            let domain = self.mesh.cell_domain(b);
            for vertex in self.mesh.cell_vertices(b) {
                for &other in around.get(vertex).into_iter().flatten() {
                    if self.mesh.cell_domain(other) == domain {
                        // Couplings go both ways for a symmetric pattern.
                        known.entry(a).or_default().insert(other);
                        known.entry(other).or_default().insert(a);
                    }
                }
            }
            known.entry(a).or_default().insert(b);
            known.entry(b).or_default().insert(a);
        }
        true
    }
}
