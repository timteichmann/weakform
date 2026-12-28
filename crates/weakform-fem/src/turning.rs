//! Curves in a plane that belong together after a rotation, such as the two sides of a circle
//! in the air gap of a motor.
//!
//! Neither side moves: each one is described as it was at the start, and only the places
//! that belong together change. The facets of both sides end at different places, so
//! integrals are taken over the pieces between all of their ends, where the integrands are
//! smooth.

use std::f64::consts::TAU;
use std::sync::{Arc, Mutex, PoisonError};

use weakform_geometry::vector::{add, scale, sub};
use weakform_kernels::map;
use weakform_mesh::{DomainId, Point, facet_vertices};
use weakform_symbolic::{Expr, Graph, Program, Symbol};

use crate::assembly::{Piece, ReferencePoint, Shape, Touch, TouchingPoint};
use crate::basis::{Tables, reference_nodes};
use crate::meeting::{Meeting, Way};
use crate::{Error, Problem, Region, State, quadrature};

/// How the places on two curves belong together.
#[derive(Clone, Debug)]
pub enum Track {
    /// Both curves are the same circle, or the same part of one.
    Circle {
        /// The angle by which the second side has turned, in radians. It may depend on time
        /// and on fields that are the same everywhere.
        angle: Expr,
        /// The angle after which everything repeats, or none for a whole circle.
        sector: Option<f64>,
        /// Whether only places count that are an odd number of sectors apart, or an even
        /// one. Otherwise all count.
        is_odd: Option<bool>,
    },
    /// Places at the same distance from the center, on two curves from inside to outside.
    Cut,
}

/// Two curves that belong together, see [`Problem::add_turning`].
#[derive(Clone)]
pub(crate) struct Turning {
    center: Point,
    kind: Kind,
    /// Those that turn with the second side.
    domains: Vec<DomainId>,
    /// The pieces for the last angle, which stays the same within a step.
    last: Arc<Mutex<Option<LastPieces>>>,
}

type LastPieces = (f64, Arc<Vec<Piece>>);

#[derive(Clone)]
enum Kind {
    Circle {
        angle: Program,
        sector: f64,
        is_odd: Option<bool>,
    },
    Cut,
}

/// A facet with the range of angles or distances that it covers.
struct Stretch {
    cell: usize,
    facet: usize,
    shape: Shape,
    /// The values at the ends of the reference facet. Angles do not jump between them.
    ends: [f64; 2],
}

/// Pieces shorter than this fraction of a facet have no effect.
const SHORTEST: f64 = 1e-10;

impl Turning {
    fn angle(&self, state: &State, problem: &Problem) -> f64 {
        let Kind::Circle { angle, .. } = &self.kind else {
            return 0.0;
        };
        let inputs = angle.symbols().iter().map(|symbol| match symbol {
            Symbol::Field(slot) => state.values[problem.fields[slot.field.0].offset],
            _ => state.time,
        });
        let mut value = [0.0];
        angle.evaluate(&inputs.collect::<Vec<_>>(), &mut Vec::new(), &mut value);
        value[0]
    }

    /// The fields that the angle depends on.
    pub fn fields(&self) -> impl Iterator<Item = usize> {
        let symbols = match &self.kind {
            Kind::Circle { angle, .. } => angle.symbols(),
            Kind::Cut => &[],
        };
        symbols.iter().filter_map(|symbol| match symbol {
            Symbol::Field(slot) => Some(slot.field.0),
            _ => None,
        })
    }

    /// The angle or distance of a place, for angles close to another one.
    fn value(&self, place: Point, near: f64) -> f64 {
        let [x, y, _] = sub(place, self.center);
        match self.kind {
            Kind::Circle { .. } => {
                let angle = y.atan2(x);
                angle + TAU * ((near - angle) / TAU).round()
            }
            Kind::Cut => x.hypot(y),
        }
    }

    fn arc(&self, problem: &Problem, (cell, facet): (usize, usize)) -> Stretch {
        let shape = Shape::new(&problem.mesh, cell);
        let [first, last] = [0.0, 1.0].map(|s| shape.place(facet, s));
        let first = self.value(first, 0.0);
        Stretch {
            cell,
            facet,
            ends: [first, self.value(last, first)],
            shape,
        }
    }
}

impl Shape {
    /// The point at a fraction of the way along a facet of a cell in a plane.
    fn place(&self, facet: usize, s: f64) -> Point {
        let reference = along(facet, s);
        self.at(reference, &Tables::reference(2, reference)).0
    }
}

/// The place in the reference triangle at a fraction of the way along a facet.
fn along(facet: usize, s: f64) -> Point {
    let corners = reference_nodes(2);
    let [first, last] = [0, 1].map(|i| corners[facet_vertices(2, facet)[i]]);
    add(first, scale(sub(last, first), s))
}

impl Stretch {
    fn low(&self) -> f64 {
        self.ends[0].min(self.ends[1])
    }

    fn high(&self) -> f64 {
        self.ends[0].max(self.ends[1])
    }

    /// The fraction of the way along the facet at which the angle or distance has a value.
    fn find(&self, turning: &Turning, value: f64) -> f64 {
        const ITERATIONS: usize = 60;
        let [first, last] = self.ends;
        // Curved facets are nearly even, so the secant through the last two places is close.
        let mut before = (0.0, first - value);
        let mut s = ((value - first) / (last - first)).clamp(0.0, 1.0);
        for _ in 0..ITERATIONS {
            let error = turning.value(self.shape.place(self.facet, s), first) - value;
            let slope = (error - before.1) / (s - before.0);
            before = (s, error);
            let slope = if slope.is_finite() && slope != 0.0 {
                slope
            } else {
                last - first
            };
            let next = (s - error / slope).clamp(0.0, 1.0);
            let change = (next - s).abs();
            s = next;
            if change < 1e-14 {
                break;
            }
        }
        s
    }
}

impl Problem {
    /// Couples two curves in a plane that belong together after a rotation around a center.
    ///
    /// Returns the number for [`Region::Meeting`]. The normals and vectors on both sides
    /// belong to different directions; use the second normal for those of the other side.
    ///
    /// # Panics
    /// If the problem is not in a plane.
    pub fn add_turning(
        &mut self,
        center: [f64; 2],
        track: &Track,
        sides: [&[Region]; 2],
    ) -> Result<usize, Error> {
        assert_eq!(self.mesh.dimension(), 2);
        let kind = match track {
            Track::Cut => Kind::Cut,
            Track::Circle {
                angle,
                sector,
                is_odd,
            } => {
                let mut graph = Graph::default();
                let root = graph.insert(angle);
                let angle = graph.compile(&[root]);
                let is_single = |field: usize| self.fields[field].element.is_uniform();
                for symbol in angle.symbols() {
                    match symbol {
                        Symbol::Time => {}
                        Symbol::Field(slot) if is_single(slot.field.0) => {}
                        _ => {
                            return Err(Error::InvalidSymbol(format!(
                                "Angle only as function of time and single numbers, not of {symbol:?}"
                            )));
                        }
                    }
                }
                Kind::Circle {
                    angle,
                    sector: sector.unwrap_or(TAU),
                    is_odd: *is_odd,
                }
            }
        };
        let sides = self.facets_of(sides);
        self.meetings.push(Meeting {
            way: Way::Turning(Box::new(Turning {
                center: [center[0], center[1], 0.0],
                kind,
                domains: Vec::new(),
                last: Arc::default(),
            })),
            sides,
        });
        Ok(self.meetings.len() - 1)
    }

    /// Whether any places of two curves belong together, which only changes on circles.
    pub fn is_meeting(&self, index: usize) -> bool {
        !self.meeting_pieces_at(index, &self.zero_state()).is_empty()
    }

    fn meeting_pieces_at(&self, index: usize, state: &State) -> Arc<Vec<Piece>> {
        match &self.meetings[index].way {
            Way::Turning(turning) => {
                self.turning_pieces(turning, &self.meetings[index].sides, state)
            }
            Way::Displacement(_) | Way::Overlap(_) => unreachable!("only for curves that turn"),
        }
    }

    /// The parts of facets of the first side with the cells on the second one.
    pub(crate) fn turning_pieces(
        &self,
        turning: &Turning,
        sides: &[Vec<(usize, usize)>; 2],
        state: &State,
    ) -> Arc<Vec<Piece>> {
        let angle = turning.angle(state, self);
        let mut last = turning.last.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some((known, pieces)) = &*last
            && *known == angle
        {
            return pieces.clone();
        }
        let pieces = Arc::new(self.find_turning_pieces(turning, sides, angle));
        *last = Some((angle, pieces.clone()));
        pieces
    }

    fn find_turning_pieces(
        &self,
        turning: &Turning,
        sides: &[Vec<(usize, usize)>; 2],
        angle: f64,
    ) -> Vec<Piece> {
        /// Facets that a thread processes at a time.
        const PART: usize = 16;
        let (sector, parity) = match turning.kind {
            Kind::Circle { sector, is_odd, .. } => (sector, is_odd),
            Kind::Cut => (f64::INFINITY, None),
        };
        // Moves a value into the first sector, and tells by how many.
        let base = |value: f64| match turning.kind {
            Kind::Circle { .. } => (value / sector).floor(),
            Kind::Cut => 0.0,
        };
        let by = |count: f64| if count == 0.0 { 0.0 } else { count * sector };
        // The other facets by their start, each with the way to its place now.
        let mut targets: Vec<(f64, f64, Stretch, f64)> = Vec::new();
        let mut longest = 0.0_f64;
        for &facet in &sides[1] {
            let arc = turning.arc(self, facet);
            let count = base(arc.low() + angle);
            let low = arc.low() + angle - by(count);
            longest = longest.max(arc.high() - arc.low());
            targets.push((low, low + arc.high() - arc.low(), arc, -count));
        }
        targets.sort_by(|a, b| a.0.total_cmp(&b.0));
        let rule = quadrature::simplex(1, self.quadrature_degree() + 2);
        let copies: &[f64] = match turning.kind {
            Kind::Circle { .. } => &[-1.0, 0.0, 1.0],
            Kind::Cut => &[0.0],
        };
        let facets = &sides[0];
        let pieces = map(facets.len().div_ceil(PART), |part| {
            let mut pieces = Vec::new();
            for &facet in facets[part * PART..].iter().take(PART) {
                let own = turning.arc(self, facet);
                let count = base(own.low());
                let low = own.low() - by(count);
                let high = low + own.high() - own.low();
                for &copy in copies {
                    let [first, last] = [low, high].map(|value| value - by(copy));
                    let start = targets.partition_point(|target| target.0 < first - longest);
                    for (from, to, other, turns) in &targets[start..] {
                        if *from >= last {
                            break;
                        }
                        let ends = [first.max(*from), last.min(*to)];
                        let sectors = count + copy + turns;
                        let is_even = sectors.rem_euclid(2.0) == 0.0;
                        if ends[1] - ends[0] <= SHORTEST * (last - first)
                            || parity.is_some_and(|is_odd| is_odd == is_even)
                        {
                            continue;
                        }
                        // From here to the values of both facets as they are described.
                        let own_way = own.low() - first;
                        let other_way = other.low() - from;
                        let ends = ends.map(|value| own.find(turning, value + own_way));
                        let mut points = Vec::with_capacity(rule.len());
                        let mut places = Vec::with_capacity(rule.len());
                        for &(local, weight) in &rule {
                            let s = ends[0] + (ends[1] - ends[0]) * local[0];
                            let position = along(own.facet, s);
                            let mut tables = Tables::reference(2, position);
                            tables.facet = Some(own.facet);
                            points.push(ReferencePoint {
                                position,
                                weight: weight * (ends[1] - ends[0]).abs(),
                                tables,
                            });
                            let place = own.shape.place(own.facet, s);
                            let value = turning.value(place, own.ends[0]) - own_way + other_way;
                            places.push(TouchingPoint {
                                index: places.len(),
                                place: along(other.facet, other.find(turning, value)),
                                facet: other.facet,
                            });
                        }
                        pieces.push(Piece {
                            cell: own.cell,
                            facet: Some(own.facet),
                            neighbor: Some(other.cell),
                            touch: Some(Touch {
                                points: places,
                                own: Some(Arc::new(points)),
                                seam: None,
                                is_opposite: false,
                            }),
                        });
                    }
                }
            }
            pieces
        });
        pieces.concat()
    }

    /// Tells which domains turn with the second side of a circle.
    pub fn set_turned_domains(&mut self, index: usize, domains: &[DomainId]) {
        if let Way::Turning(turning) = &mut self.meetings[index].way {
            turning.domains = domains.to_vec();
        }
    }

    /// The movement of a domain since the start, if it turns.
    pub fn turn_of(&self, domain: DomainId, state: &State) -> Option<Turn> {
        self.meetings.iter().find_map(|meeting| match &meeting.way {
            Way::Turning(turning) if turning.domains.contains(&domain) => {
                let (sin, cos) = turning.angle(state, self).sin_cos();
                Some(Turn {
                    center: turning.center,
                    sin,
                    cos,
                })
            }
            _ => None,
        })
    }
}

/// A rotation in a plane.
#[derive(Clone, Copy, Debug)]
pub struct Turn {
    center: Point,
    sin: f64,
    cos: f64,
}

impl Turn {
    pub fn vector(&self, [x, y, z]: Point) -> Point {
        let (sin, cos) = (self.sin, self.cos);
        [cos * x - sin * y, sin * x + cos * y, z]
    }

    pub fn point(&self, point: Point) -> Point {
        add(self.center, self.vector(sub(point, self.center)))
    }
}
