//! Areas between curves on a surface.

use std::f64::consts::TAU;
use std::sync::Arc;

use weakform_geometry::hash::{HashMap, HashSet};
use weakform_geometry::vector::{Point, add, cross, distance, dot, norm, scale, sub, unit};
use weakform_geometry::{Chart, Curve, Edge, EdgeUse, Frame, Surface};

use crate::combine::THINNEST;
use crate::curves::closest;
use crate::open::{chart_line, widest_gap};

type Point2 = [f64; 2];

/// Largest distance of a curve from the straight lines that replace it, compared to
/// their length.
const DEVIATION: f64 = 5e-3;

fn cross2(a: Point2, b: Point2) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn sub2(a: Point2, b: Point2) -> Point2 {
    [a[0] - b[0], a[1] - b[1]]
}

fn middle2(a: Point2, b: Point2) -> Point2 {
    [(a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0]
}

fn length2(a: Point2) -> f64 {
    a[0].hypot(a[1])
}

/// Distance of a point from a straight line between two others.
fn segment_distance(point: Point, a: Point, b: Point) -> f64 {
    let along = sub(b, a);
    let t = dot(sub(point, a), along) / dot(along, along).max(f64::MIN_POSITIVE);
    distance(point, add(a, scale(along, t.clamp(0.0, 1.0))))
}

/// A point of a surface at which the chart is not unique.
struct Pole {
    point: Point,
    /// The coordinate that runs around the pole.
    axis: usize,
    /// The sign of its change counterclockwise.
    sign: f64,
}

/// A curve as a chain of short straight lines.
struct Line {
    curve: Curve,
    /// Points in the chart, without jumps where coordinates repeat.
    path: Vec<Point2>,
    /// The same on the surface.
    points: Vec<Point>,
    low: Point2,
    high: Point2,
}

/// The place where a path crosses a line.
struct Hit {
    /// Position along the path.
    position: f64,
    line: usize,
    /// Whether the path goes from the right to the left side of the line.
    enters_left: bool,
}

/// A path between two lines.
struct Walk {
    /// Whether it starts on the left side of the first line.
    starts_left: bool,
    hits: Vec<Hit>,
    /// Whether it crosses the second line, at its end, from the right to the left side.
    enters_left: bool,
}

/// Curves on a surface.
struct Drawing {
    chart: Chart,
    /// Makes the chart look as if seen from the tip of the normal.
    mirror: f64,
    periods: [Option<f64>; 2],
    /// Limits of the chart, if it has any.
    limits: [Option<[f64; 2]>; 2],
    poles: Vec<Pole>,
    lines: Vec<Line>,
    /// Points closer than this are the same.
    tolerance: f64,
}

/// A chart of a sphere that is projected from a place without curves.
///
/// Places are spread by a Fibonacci lattice.
fn sphere_chart(frame: &Frame, radius: f64, curves: &[&Curve]) -> Chart {
    const SAMPLES: u32 = 200;
    let points: Vec<Point> = curves
        .iter()
        .flat_map(|curve| (0..=16).map(|i| curve.point(f64::from(i) / 16.0)))
        .collect();
    let golden = std::f64::consts::PI * (3.0 - 5.0_f64.sqrt());
    let candidates = (0..SAMPLES).map(|i| {
        let z = 1.0 - (2.0 * f64::from(i) + 1.0) / f64::from(SAMPLES);
        let (sin, cos) = (golden * f64::from(i)).sin_cos();
        let distance = (1.0 - z * z).sqrt();
        frame.direction([distance * cos, distance * sin, z])
    });
    let clearance = |direction: Point| {
        let point = add(frame.origin, scale(direction, radius));
        let distances = points.iter().map(|&p| distance(p, point));
        distances.fold(f64::INFINITY, f64::min)
    };
    let best = candidates
        .map(|direction| (clearance(direction), direction))
        .max_by(|a, b| a.0.total_cmp(&b.0));
    let direction = best.map_or(frame.z, |best| best.1);
    Chart::Sphere {
        frame: Frame::new(frame.origin, direction, None).unwrap_or(*frame),
        radius,
    }
}

impl Drawing {
    fn new(surface: &Surface, curves: &[&Curve], tolerance: f64) -> Self {
        let chart = match surface {
            Surface::Sphere { frame, radius } => sphere_chart(frame, *radius, curves),
            _ => Chart::new(surface),
        };
        let mut poles = Vec::new();
        let mut limits = [None; 2];
        match surface {
            Surface::Cone(cone) => poles.push(Pole {
                point: cone.tip(),
                axis: 0,
                sign: -1.0,
            }),
            Surface::Patch(patch) => {
                let periods = patch.periods();
                for axis in 0..2 {
                    if periods[axis].is_none() {
                        limits[axis] = Some(patch.limits()[axis]);
                    }
                    for (end, pole) in patch.poles(axis).into_iter().enumerate() {
                        let Some(pole) = pole else { continue };
                        let mut position = [patch.limits()[0][0], patch.limits()[1][0]];
                        position[axis] = pole;
                        poles.push(Pole {
                            point: patch.at(position).point,
                            axis: 1 - axis,
                            sign: if (axis == 1) == (end == 0) { -1.0 } else { 1.0 },
                        });
                    }
                }
            }
            _ => {}
        }
        let mut drawing = Drawing {
            mirror: if matches!(chart, Chart::Sphere { .. }) {
                -1.0
            } else {
                1.0
            },
            periods: chart.periods(),
            chart,
            limits,
            poles,
            lines: Vec::new(),
            tolerance,
        };
        drawing.lines = curves.iter().map(|curve| drawing.draw(curve)).collect();
        drawing
    }

    fn position(&self, point: Point, near: Option<Point2>) -> Point2 {
        let [u, v] = match near {
            Some([u, v]) => self.chart.coordinates_near(point, [u * self.mirror, v]),
            None => self.chart.coordinates(point),
        };
        [u * self.mirror, v]
    }

    fn point(&self, [u, v]: Point2) -> Point {
        self.chart.point([u * self.mirror, v])
    }

    fn pole_at(&self, point: Point) -> Option<&Pole> {
        let is_near = |pole: &&Pole| distance(pole.point, point) <= 10.0 * self.tolerance;
        self.poles.iter().find(is_near)
    }

    fn draw(&self, curve: &Curve) -> Line {
        let count = match (curve, &self.chart) {
            (Curve::Line { .. }, Chart::Plane(_)) => 2,
            (Curve::Line { .. }, _) => 6,
            (Curve::Spline { .. }, _) => 32,
            _ => 16,
        };
        // Coordinates jump at poles, so that lines have to end shortly before them.
        let [start, end] = [0.0, 1.0].map(|t| {
            let is_pole = self.pole_at(curve.point(t)).is_some();
            if is_pole { 1e-3 + t * (1.0 - 2e-3) } else { t }
        });
        let first = curve.point(start);
        let mut line = Line {
            curve: curve.clone(),
            path: vec![self.position(first, None)],
            points: vec![first],
            low: [0.0; 2],
            high: [0.0; 2],
        };
        for i in 0..count {
            let [from, to] = [i, i + 1].map(|i| {
                let part = f64::from(i) / f64::from(count);
                start * (1.0 - part) + end * part
            });
            self.extend(&mut line, [from, to], 7);
        }
        line.low = [0, 1].map(|i| line.path.iter().map(|p| p[i]).fold(f64::INFINITY, f64::min));
        line.high = [0, 1].map(|i| {
            let values = line.path.iter().map(|p| p[i]);
            values.fold(f64::NEG_INFINITY, f64::max)
        });
        line
    }

    /// Continues a line along a piece of its curve, dividing the piece where it bends.
    fn extend(&self, line: &mut Line, [from, to]: [f64; 2], depth: u32) {
        let last = line.path.len() - 1;
        let (start, start_point) = (line.path[last], line.points[last]);
        let half = (from + to) / 2.0;
        let middle_point = line.curve.point(half);
        let middle = self.position(middle_point, Some(start));
        let end_point = line.curve.point(to);
        let end = self.position(end_point, Some(middle));
        let chord = sub2(end, start);
        let length = length2(chord);
        let bends = cross2(chord, sub2(middle, start)).abs() > DEVIATION * length * length;
        let length = distance(start_point, end_point);
        let bends_on_surface =
            segment_distance(middle_point, start_point, end_point) > DEVIATION * length;
        if depth > 0 && (bends || bends_on_surface) {
            self.extend(line, [from, half], depth - 1);
            self.extend(line, [half, to], depth - 1);
        } else {
            line.path.push(end);
            line.points.push(end_point);
        }
    }

    /// Extent of all lines in the chart.
    fn extent(&self) -> [Point2; 2] {
        let low = |i: usize| {
            let values = self.lines.iter().map(|line| line.low[i]);
            values.fold(f64::INFINITY, f64::min)
        };
        let high = |i: usize| {
            let values = self.lines.iter().map(|line| line.high[i]);
            values.fold(f64::NEG_INFINITY, f64::max)
        };
        [[low(0), low(1)], [high(0), high(1)]]
    }

    /// Finds all lines between two points, with positions from 0 to 1.
    ///
    /// Lines that begin or end with a piece around these points are left out there.
    /// Returns `None` if a corner of a line or an end of the path is hit.
    fn hits(&self, a: Point2, b: Point2) -> Option<Vec<Hit>> {
        let direction = sub2(b, a);
        let length = length2(direction);
        let mut hits = Vec::new();
        let (low, high) = (
            [a[0].min(b[0]), a[1].min(b[1])],
            [a[0].max(b[0]), a[1].max(b[1])],
        );
        for (index, line) in self.lines.iter().enumerate() {
            // Repetitions of the line that can reach the path.
            let shifts = [0, 1].map(|i| match self.periods[i] {
                Some(period) => {
                    let first = ((low[i] - line.high[i]) / period).ceil() as i64;
                    let last = ((high[i] - line.low[i]) / period).floor() as i64;
                    (first, last, period)
                }
                None if line.low[i] <= high[i] && low[i] <= line.high[i] => (0, 0, 0.0),
                None => (0, -1, 0.0),
            });
            for first in shifts[0].0..=shifts[0].1 {
                for second in shifts[1].0..=shifts[1].1 {
                    let shift = [first as f64 * shifts[0].2, second as f64 * shifts[1].2];
                    let place = |p: Point2| [p[0] + shift[0], p[1] + shift[1]];
                    for ends in line.path.windows(2) {
                        let (p, q) = (place(ends[0]), place(ends[1]));
                        let [side_p, side_q] =
                            [p, q].map(|p| cross2(direction, sub2(p, a)) / length);
                        let small = 1e-11 * (length + length2(sub2(q, p)));
                        let along = |p: Point2| {
                            let offset = sub2(p, a);
                            (offset[0] * direction[0] + offset[1] * direction[1])
                                / (length * length)
                        };
                        if side_p.abs().min(side_q.abs()) < small {
                            let is_met = [(p, side_p), (q, side_q)].iter().any(|&(p, side)| {
                                side.abs() < small && (-1e-9..=1.0 + 1e-9).contains(&along(p))
                            });
                            if is_met {
                                return None;
                            }
                        }
                        if (side_p > 0.0) == (side_q > 0.0) {
                            continue;
                        }
                        let part = side_p / (side_p - side_q);
                        let chord = sub2(q, p);
                        let position = along([p[0] + part * chord[0], p[1] + part * chord[1]]);
                        // The piece from which the path starts, or at which it ends.
                        let center = middle2(p, q);
                        let is_end = [a, b]
                            .iter()
                            .any(|&end| length2(sub2(end, center)) < 1e-9 * length2(chord));
                        if is_end {
                            continue;
                        }
                        // The line passes through the start or the end of the path.
                        if position.abs().min((position - 1.0).abs()) < 1e-9 {
                            return None;
                        }
                        if !(0.0..=1.0).contains(&position) {
                            continue;
                        }
                        hits.push(Hit {
                            position,
                            line: index,
                            enters_left: cross2(chord, direction) > 0.0,
                        });
                    }
                }
            }
        }
        hits.sort_by(|a, b| a.position.total_cmp(&b.position));
        Some(hits)
    }

    /// Finds all lines on a path with a bend that avoids their corners.
    ///
    /// `check` can refuse a path because of its bend.
    fn walk(
        &self,
        a: Point2,
        b: Point2,
        check: impl Fn(Point2) -> bool,
    ) -> Option<(Point2, Vec<Hit>)> {
        const BENDS: [f64; 10] = [
            0.013_71, -0.031_9, 0.092_3, -0.171, 0.281, -0.397, 0.0031, -0.617, 0.871, -1.13,
        ];
        let direction = sub2(b, a);
        BENDS.iter().find_map(|bend| {
            // Lines are often arranged regularly.
            let bend = [
                a[0] + 0.4637 * direction[0] - bend * direction[1],
                a[1] + 0.4637 * direction[1] + bend * direction[0],
            ];
            if !check(bend) {
                return None;
            }
            let mut hits = self.hits(a, bend)?;
            let second = self.hits(bend, b)?;
            hits.extend(second.into_iter().map(|hit| Hit {
                position: hit.position + 1.0,
                ..hit
            }));
            Some((bend, hits))
        })
    }

    /// The direction of the piece in the middle of a line, and the center of the piece.
    fn center(&self, line: usize) -> (Point2, Point2) {
        let path = &self.lines[line].path;
        let piece = path.len() / 2 - 1;
        self.piece(line, piece)
    }

    fn piece(&self, line: usize, piece: usize) -> (Point2, Point2) {
        let path = &self.lines[line].path;
        let (p, q) = (path[piece], path[piece + 1]);
        (sub2(q, p), middle2(p, q))
    }

    /// A path from the center of one line to that of another one, moved by periods.
    fn connect(&self, from: usize, to: usize, shift: Point2) -> Option<Walk> {
        let (first, start) = self.center(from);
        let (last, end) = self.center(to);
        let end = [end[0] + shift[0], end[1] + shift[1]];
        let is_steep = |direction: Point2, piece: Point2| {
            cross2(piece, direction).abs() > 1e-6 * length2(piece) * length2(direction)
        };
        let check =
            |bend: Point2| is_steep(sub2(bend, start), first) && is_steep(sub2(end, bend), last);
        let (bend, hits) = self.walk(start, end, check)?;
        Some(Walk {
            starts_left: cross2(first, sub2(bend, start)) > 0.0,
            hits,
            enters_left: cross2(last, sub2(end, bend)) > 0.0,
        })
    }

    /// The angle at which a curve leaves one of its ends, counterclockwise.
    fn departure(&self, curve: &Curve, reversed: bool, step: f64) -> f64 {
        let start = if reversed { 1.0 } else { 0.0 };
        let [point, slope, _] = curve.evaluate(start);
        let shift = (step / norm(slope)).min(0.1);
        let near = curve.point((start - shift).abs());
        if let Some(pole) = self.pole_at(point) {
            let around = self.position(near, None)[pole.axis];
            let period = self.periods[pole.axis].unwrap_or(TAU);
            return pole.sign * around * TAU / period;
        }
        let from = self.position(point, None);
        let to = self.position(near, Some(from));
        (to[1] - from[1]).atan2(to[0] - from[0])
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Place {
    Inside,
    Outside,
    Boundary,
}

/// A part of a surface within closed loops.
pub(crate) struct Region {
    pub surface: Surface,
    /// Loops with the region on their left side, as seen from the tip of the normal.
    pub loops: Vec<Vec<EdgeUse>>,
    drawing: Drawing,
    /// Whether the region is on the left and on the right side of each line.
    sides: Vec<[bool; 2]>,
    /// The line of each edge.
    lines: HashMap<usize, usize>,
}

impl Region {
    pub fn new(
        surface: &Surface,
        loops: &[Vec<EdgeUse>],
        edges: &[Edge],
        tolerance: f64,
    ) -> Result<Self, String> {
        let mut lines = HashMap::default();
        let mut curves = Vec::new();
        for current in loops.iter().flatten() {
            lines.entry(current.edge).or_insert_with(|| {
                curves.push(&edges[current.edge].curve);
                curves.len() - 1
            });
        }
        let drawing = Drawing::new(surface, &curves, tolerance);
        let mut region = Region {
            surface: surface.clone(),
            loops: loops.to_vec(),
            sides: vec![[false; 2]; curves.len()],
            drawing,
            lines,
        };
        region.orient()?;
        for current in region.loops.iter().flatten() {
            let line = region.lines[&current.edge];
            region.sides[line][usize::from(current.reversed)] = true;
        }
        Ok(region)
    }

    /// The coordinate that changes by a period along a loop.
    fn ring_axis(&self, path: &[EdgeUse]) -> Option<usize> {
        (0..2).find(|&i| {
            let changes = path.iter().map(|current| {
                let path = &self.drawing.lines[self.lines[&current.edge]].path;
                let change = path[path.len() - 1][i] - path[0][i];
                if current.reversed { -change } else { change }
            });
            let sum: f64 = changes.sum();
            self.drawing.periods[i].is_some_and(|period| sum.abs() > 0.5 * period)
        })
    }

    /// Curves around the poles of a long surface, which separate them from the rest.
    ///
    /// The chart around a pole is only suitable for its surroundings.
    pub fn pole_curves(&self) -> Vec<Curve> {
        const STEPS: u32 = 200;
        let Surface::Patch(patch) = &self.surface else {
            return Vec::new();
        };
        let mut curves = Vec::new();
        for (index, pole) in self.drawing.poles.iter().enumerate() {
            let (around, along) = (pole.axis, 1 - pole.axis);
            if patch.periods()[around].is_none() {
                continue;
            }
            let limits = patch.limits();
            let is_low = patch.poles(along)[0].is_some() && {
                let first = |other: &Pole| other.axis == pole.axis;
                self.drawing.poles.iter().position(first) == Some(index)
            };
            let place = |turn: f64, part: f64| {
                let part = if is_low { part } else { 1.0 - part };
                let mut position = [0.0; 2];
                position[around] = limits[around][0] * (1.0 - turn) + limits[around][1] * turn;
                position[along] = limits[along][0] * (1.0 - part) + limits[along][1] * part;
                position
            };
            let point = |turn: f64, part: f64| patch.at(place(turn, part)).point;
            if self.locate(point(0.37, 1e-3)) != Place::Inside {
                continue;
            }
            // The last place at which the surface is about as wide as it is long.
            let (mut length, mut best) = (0.0, None);
            for i in 1..=STEPS {
                let part = f64::from(i) / f64::from(STEPS);
                let before = f64::from(i - 1) / f64::from(STEPS);
                length += distance(point(0.0, before), point(0.0, part));
                let ring = (0..16).map(|k| {
                    let turns = [k, k + 1].map(|k| f64::from(k) / 16.0);
                    distance(point(turns[0], part), point(turns[1], part))
                });
                if ring.sum::<f64>() / TAU >= 0.6 * length {
                    best = Some((i, part));
                }
            }
            let Some((_, part)) = best.filter(|best| best.0 < STEPS) else {
                continue;
            };
            // Nothing has to be divided if the region ends before.
            let curve = Curve::OnSurface {
                chart: self.drawing.chart.clone(),
                start: place(0.0, part),
                end: place(1.0, part),
            };
            let is_inside = |i: i32| self.locate(curve.point(f64::from(i) / 8.0)) != Place::Outside;
            if (0..8).any(is_inside) {
                curves.push(curve);
            }
        }
        curves
    }

    /// Curves along which the surface has a sharp edge.
    pub fn crease_curves(&self) -> Vec<Curve> {
        let Surface::Patch(patch) = &self.surface else {
            return Vec::new();
        };
        let limits = patch.limits();
        let mut curves = Vec::new();
        for axis in 0..2 {
            let mut places = patch.creases(axis);
            if let (&[place], Some(period)) = (&places[..], patch.periods()[axis]) {
                // A single line does not divide a surface that is closed.
                places.push(place + period / 2.0);
            }
            curves.extend(places.into_iter().map(|place| {
                let ends = [0, 1].map(|end| {
                    let mut position = [place; 2];
                    position[1 - axis] = limits[1 - axis][end];
                    position
                });
                Curve::OnSurface {
                    chart: Chart::Patch {
                        patch: Arc::clone(patch),
                        turned: false,
                    },
                    start: ends[0],
                    end: ends[1],
                }
            }));
        }
        curves
    }

    /// Curves that divide a region around a closed surface into parts that do not run
    /// around it, or none if this is not necessary.
    pub fn dividing_curves(&self) -> Vec<Curve> {
        let drawing = &self.drawing;
        // The chart around a pole on the boundary covers everything around it.
        let reaches_pole = |line: &Line| {
            [0.0, 1.0]
                .iter()
                .any(|&t| drawing.pole_at(line.curve.point(t)).is_some())
        };
        if drawing.lines.iter().any(reaches_pole) {
            return Vec::new();
        }
        let axes: Vec<Option<usize>> = self.loops.iter().map(|path| self.ring_axis(path)).collect();
        // The mesher cuts faces open along a straight line, which only works between
        // two circles.
        let [low, high] = drawing.extent();
        let is_simple = self.loops.iter().zip(&axes).all(|(path, axis)| {
            axis.is_some_and(|axis| {
                let across = 1 - axis;
                let limit = 1e-3 * (high[across] - low[across]);
                let mut lines = path.iter().map(|e| &drawing.lines[self.lines[&e.edge]]);
                let is_flat = lines.all(|line| line.high[across] - line.low[across] < limit);
                is_flat && (path.len() == 1 || drawing.periods.contains(&None))
            })
        });
        if is_simple {
            return Vec::new();
        }
        let mut rings = axes.iter().copied().flatten();
        if let Some(axis) = rings.next() {
            // Faces with a single ring contain a pole and have a chart around it.
            return match rings.next() {
                Some(other) if other == axis => self.curves_across(axis, &axes),
                _ => Vec::new(),
            };
        }
        if drawing.periods.contains(&None) {
            return Vec::new();
        }
        // On a ring, all loops can be openings in the whole surface.
        let area = |path: &Vec<EdgeUse>| {
            let areas = path.iter().map(|current| {
                let path = &drawing.lines[self.lines[&current.edge]].path;
                let sum: f64 = path.windows(2).map(|ends| cross2(ends[0], ends[1])).sum();
                if current.reversed { -sum } else { sum }
            });
            areas.sum::<f64>()
        };
        if self.loops.iter().any(|path| area(path) > 0.0) {
            return Vec::new();
        }
        [0, 1]
            .into_iter()
            .flat_map(|axis| self.curves_across(axis, &axes))
            .collect()
    }

    /// Two curves at different places along an axis, far from the corners of the region.
    fn curves_across(&self, axis: usize, rings: &[Option<usize>]) -> Vec<Curve> {
        let drawing = &self.drawing;
        let Some(period) = drawing.periods[axis] else {
            return Vec::new();
        };
        let mut avoided = Vec::new();
        for (path, ring) in self.loops.iter().zip(rings) {
            let lines = path.iter().map(|e| &drawing.lines[self.lines[&e.edge]]);
            if ring.is_some() && path.len() == 1 {
                continue;
            }
            for line in lines {
                avoided.extend([
                    line.low[axis],
                    line.high[axis],
                    line.path[0][axis],
                    line.path[line.path.len() - 1][axis],
                ]);
            }
        }
        let first = widest_gap(&avoided, period, None).unwrap_or(0.25 * period);
        let second = widest_gap(&avoided, period, Some(first)).unwrap_or(first + period / 2.0);
        let [low, high] = drawing.extent();
        let across = 1 - axis;
        let margin = 0.01 * (high[across] - low[across]);
        let (mut start, mut end) = (low[across] - margin, high[across] + margin);
        if let Some(period) = drawing.periods[across] {
            end = start + period;
        }
        if let Some([low, high]) = drawing.limits[across] {
            (start, end) = (start.max(low), end.min(high));
        }
        [first, second]
            .map(|place| {
                let ends = [start, end].map(|along| {
                    let mut position = [place; 2];
                    position[across] = along;
                    position
                });
                chart_line(&self.surface, &drawing.chart, ends)
            })
            .to_vec()
    }

    /// Turns loops around if they run in the wrong direction.
    fn orient(&mut self) -> Result<(), String> {
        let drawing = &self.drawing;
        let periods = drawing.periods;
        let is_given = match self.surface {
            Surface::Sphere { .. } | Surface::Torus { .. } => true,
            // A single loop around it does not tell which side is meant.
            Surface::Patch(_) => {
                let rings = self
                    .loops
                    .iter()
                    .filter(|path| self.ring_axis(path).is_some());
                let rings = rings.count();
                let has_pole = !drawing.poles.is_empty();
                (periods[0].is_some() && periods[1].is_some())
                    || rings % 2 == 1
                    || (rings == 0 && has_pole)
            }
            _ => false,
        };
        if is_given || self.loops.is_empty() {
            return Ok(());
        }
        // The surface continues without limits beyond the region along this axis.
        let axis = usize::from(periods[1].is_none());
        let [low, high] = drawing.extent();
        let size = length2(sub2(high, low));
        let mut turned = Vec::new();
        for (index, path) in self.loops.iter().enumerate() {
            let line = self.lines[&path[0].edge];
            let (piece, start) = drawing.center(line);
            let mut end = [start[0] + 0.017 * size, start[1] + 0.013 * size];
            end[axis] = high[axis] + 0.3 * size;
            let check = |bend: Point2| {
                let direction = sub2(bend, start);
                cross2(piece, direction).abs() > 1e-6 * length2(piece) * length2(direction)
            };
            let (bend, hits) = drawing
                .walk(start, end, check)
                .ok_or("too many consecutive face corners")?;
            let starts_left = cross2(piece, sub2(bend, start)) > 0.0;
            let starts_inside = hits.len() % 2 == 1;
            let is_left = starts_left == starts_inside;
            if is_left == path[0].reversed {
                turned.push(index);
            }
        }
        for index in turned {
            let path = &mut self.loops[index];
            path.reverse();
            path.iter_mut().for_each(|e| e.reversed = !e.reversed);
        }
        Ok(())
    }

    /// Whether a point of the surface belongs to the region.
    pub fn locate(&self, point: Point) -> Place {
        let tolerance = self.drawing.tolerance;
        // Close to the boundary, its exact shape matters.
        let mut nearest: Option<(f64, f64, usize)> = None;
        // The distance to all lines that are too far away for this.
        let mut others = f64::INFINITY;
        for (index, line) in self.drawing.lines.iter().enumerate() {
            let (mut is_near, mut lowest) = (false, f64::INFINITY);
            for ends in line.points.windows(2) {
                let gap = segment_distance(point, ends[0], ends[1]);
                let length = distance(ends[0], ends[1]);
                is_near |= gap <= 2.0 * tolerance + 4.0 * DEVIATION * length;
                lowest = lowest.min(gap);
            }
            if is_near {
                let (t, gap) = closest(&line.curve, point);
                if nearest.is_none_or(|best| gap < best.1) {
                    nearest = Some((t, gap, index));
                }
            } else {
                others = others.min(lowest);
            }
        }
        if let Some((t, gap, index)) = nearest {
            if gap <= tolerance {
                return Place::Boundary;
            }
            let [foot, slope, _] = self.drawing.lines[index].curve.evaluate(t);
            let (_, normal) = self.surface.signed_distance(point);
            let offset = sub(point, foot);
            let side = dot(cross(normal, slope), offset) / (norm(slope) * gap);
            if t > 0.0 && t < 1.0 && side.abs() > 0.5 && gap < others {
                let is_inside = self.sides[index][usize::from(side < 0.0)];
                return if is_inside {
                    Place::Inside
                } else {
                    Place::Outside
                };
            }
        }
        if self.contains(self.drawing.position(point, None)) {
            Place::Inside
        } else {
            Place::Outside
        }
    }

    /// Whether a position in the chart belongs to the region, up to the difference
    /// between curves and straight lines.
    fn contains(&self, position: Point2) -> bool {
        let drawing = &self.drawing;
        let nearest = |p: Point2| {
            std::array::from_fn(|i| match drawing.periods[i] {
                Some(period) => p[i] + ((position[i] - p[i]) / period).round() * period,
                None => p[i],
            })
        };
        // Paths to a few of the closest lines, since corners can be in the way.
        let mut targets: Vec<(f64, usize, Point2, Point2)> = Vec::new();
        for (index, line) in drawing.lines.iter().enumerate() {
            let pieces = (0..line.path.len() - 1).map(|piece| {
                let (direction, center) = drawing.piece(index, piece);
                let center = nearest(center);
                let gap = length2(sub2(center, position));
                (gap, index, direction, center)
            });
            targets.extend(pieces.min_by(|a, b| a.0.total_cmp(&b.0)));
        }
        targets.sort_by(|a, b| a.0.total_cmp(&b.0));
        for (_, line, piece, end) in targets {
            let check = |bend: Point2| {
                let direction = sub2(end, bend);
                cross2(piece, direction).abs() > 1e-6 * length2(piece) * length2(direction)
            };
            let Some((bend, hits)) = drawing.walk(position, end, check) else {
                continue;
            };
            let last = Hit {
                position: 2.0,
                line,
                enters_left: cross2(piece, sub2(end, bend)) > 0.0,
            };
            let first = hits.first().unwrap_or(&last);
            return self.sides[first.line][usize::from(first.enters_left)];
        }
        // Without any boundary, everything belongs to it.
        true
    }

    /// The lowest and the highest position in the chart of a box around the region.
    ///
    /// Spheres have none, since their chart does not cover them.
    pub fn window(&self) -> Option<[Point2; 2]> {
        let drawing = &self.drawing;
        let [mut low, mut high] = drawing.extent();
        for i in 0..2 {
            if let (Some([start, end]), false) = (drawing.limits[i], drawing.poles.is_empty()) {
                // The region can contain a pole.
                (low[i], high[i]) = (start, end);
            }
            if let Some(period) = drawing.periods[i]
                && (self.loops.is_empty() || high[i] - low[i] > 0.5 * period)
            {
                low[i] = if low[i].is_finite() { low[i] } else { 0.0 };
                high[i] = low[i] + period;
            }
        }
        match self.surface {
            Surface::Sphere { .. } => return None,
            // The tip is infinitely far away, so the window ends shortly before it.
            Surface::Cone(cone) => {
                let reach = 7.0 / cone.half_angle.sin();
                let axes = self.loops.iter().filter_map(|path| self.ring_axis(path));
                let has_tip = axes.count() == 1;
                low[1] = if has_tip {
                    high[1] - reach
                } else {
                    low[1].max(high[1] - reach)
                };
            }
            Surface::Torus { .. } => {
                high = [0, 1].map(|i| low[i] + drawing.periods[i].unwrap_or(0.0));
            }
            _ => {}
        }
        Some([low, high])
    }

    pub fn point(&self, position: Point2) -> Point {
        self.drawing.point(position)
    }
}

/// A piece of a surface between curves.
pub(crate) struct Area {
    /// Indices of the regions to which it belongs.
    pub members: Vec<usize>,
    /// Loops with the area on their left side.
    pub loops: Vec<Vec<EdgeUse>>,
    /// Points far from the boundary, beginning with the furthest one.
    pub samples: Vec<Point>,
}

fn find(parents: &mut [usize], mut index: usize) -> usize {
    while parents[index] != index {
        parents[index] = parents[parents[index]];
        index = parents[index];
    }
    index
}

fn unite(parents: &mut [usize], a: usize, b: usize) {
    let (a, b) = (find(parents, a), find(parents, b));
    parents[a.max(b)] = a.min(b);
}

/// Divides regions on the same surface along their boundaries and along other edges.
pub(crate) fn divide(
    regions: &[Region],
    inner: &HashSet<usize>,
    edges: &[Edge],
    tolerance: f64,
) -> Result<Vec<Area>, String> {
    let surface = &regions[0].surface;
    let boundaries = regions.iter().flat_map(|region| region.loops.iter());
    let mut used: HashSet<usize> = boundaries.flatten().map(|e| e.edge).collect();
    let mut inner: HashSet<usize> = inner.difference(&used).copied().collect();
    // Edges that end freely do not divide anything.
    loop {
        let mut counts: HashMap<usize, usize> = HashMap::default();
        for &edge in used.iter().chain(&inner) {
            for vertex in edges[edge].vertices {
                *counts.entry(vertex).or_default() += 1;
            }
        }
        let before = inner.len();
        inner.retain(|&edge| edges[edge].vertices.iter().all(|v| counts[v] > 1));
        if inner.len() == before {
            break;
        }
    }
    used.extend(inner);
    let mut used: Vec<usize> = used.into_iter().collect();
    used.sort_unstable();
    let curves: Vec<&Curve> = used.iter().map(|&edge| &edges[edge].curve).collect();
    let drawing = Drawing::new(surface, &curves, tolerance);

    let cycles = cycles(&drawing, &used, edges)?;
    let line_of: HashMap<usize, usize> = used.iter().enumerate().map(|(i, &e)| (e, i)).collect();
    // The cycle on the left and on the right side of each line.
    let mut cycle_at = vec![[0; 2]; used.len()];
    for (index, cycle) in cycles.iter().enumerate() {
        for current in cycle {
            cycle_at[line_of[&current.edge]][usize::from(current.reversed)] = index;
        }
    }

    // Cycles around the same area are found by paths between connected edges.
    let mut groups: HashMap<usize, usize> = HashMap::default();
    let mut parents: Vec<usize> = (0..used.len()).collect();
    for (line, &edge) in used.iter().enumerate() {
        for vertex in edges[edge].vertices {
            let other = *groups.entry(vertex).or_insert(line);
            unite(&mut parents, other, line);
        }
    }
    let heads: Vec<usize> = (0..used.len())
        .filter(|&line| find(&mut parents, line) == line)
        .collect();
    let mut connected: Vec<usize> = (0..cycles.len()).collect();
    let mut pairs: Vec<(usize, usize, Point2)> = Vec::new();
    if let Some((&first, others)) = heads.split_first() {
        pairs.extend(others.iter().map(|&other| (first, other, [0.0; 2])));
    }
    if let [Some(first), Some(second)] = drawing.periods {
        for &head in &heads {
            pairs.push((head, head, [first, 0.0]));
            pairs.push((head, head, [0.0, second]));
        }
    }
    for (from, to, shift) in pairs {
        let walk = drawing.connect(from, to, shift).ok_or_else(|| {
            let limit = THINNEST * tolerance;
            format!("curves on face closer than {limit:.1e} m")
        })?;
        let side = |line: usize, is_left: bool| cycle_at[line][usize::from(!is_left)];
        let mut current = side(from, walk.starts_left);
        for hit in &walk.hits {
            unite(&mut connected, current, side(hit.line, !hit.enters_left));
            current = side(hit.line, hit.enters_left);
        }
        unite(&mut connected, current, side(to, !walk.enters_left));
    }

    let mut areas: Vec<Vec<usize>> = vec![Vec::new(); cycles.len()];
    for cycle in 0..cycles.len() {
        areas[find(&mut connected, cycle)].push(cycle);
    }
    let mut result = Vec::new();
    for area in areas.into_iter().filter(|area| !area.is_empty()) {
        let loops: Vec<Vec<EdgeUse>> = area.iter().map(|&cycle| cycles[cycle].clone()).collect();
        let is_member = |region: &&(usize, &Region)| {
            let region = region.1;
            // Its own boundary tells it best.
            let known = loops.iter().flatten().find_map(|current| {
                let line = *region.lines.get(&current.edge)?;
                Some(region.sides[line][usize::from(current.reversed)])
            });
            known.unwrap_or_else(|| {
                let lengths = loops.iter().flatten().map(|current| {
                    let curve = &edges[current.edge].curve;
                    (curve.length(), curve)
                });
                let longest = lengths.max_by(|a, b| a.0.total_cmp(&b.0));
                longest.is_some_and(|(_, curve)| region.locate(curve.point(0.5)) == Place::Inside)
            })
        };
        let regions: Vec<(usize, &Region)> = regions.iter().enumerate().collect();
        let members: Vec<usize> = regions.iter().filter(is_member).map(|r| r.0).collect();
        if !members.is_empty() {
            let lines: Vec<(usize, bool)> = loops
                .iter()
                .flatten()
                .map(|current| (line_of[&current.edge], current.reversed))
                .collect();
            result.push(Area {
                members,
                samples: interior_points(&drawing, &lines),
                loops,
            });
        }
    }
    Ok(result)
}

/// Follows the edges around all areas between them, with the area on the left.
fn cycles(drawing: &Drawing, used: &[usize], edges: &[Edge]) -> Result<Vec<Vec<EdgeUse>>, String> {
    let end = |edge: EdgeUse, side: usize| {
        let side = if edge.reversed { 1 - side } else { side };
        edges[edge.edge].vertices[side]
    };
    let uses = used
        .iter()
        .flat_map(|&edge| [false, true].map(|reversed| EdgeUse { edge, reversed }));
    // Edges that leave each vertex, ordered counterclockwise.
    let mut leaving: HashMap<usize, Vec<(f64, EdgeUse)>> = HashMap::default();
    for current in uses.clone() {
        let around = leaving.entry(end(current, 0)).or_default();
        around.push((0.0, current));
    }
    for around in leaving.values_mut() {
        let lengths = around.iter().map(|(_, e)| edges[e.edge].curve.length());
        let shortest = lengths.fold(f64::INFINITY, f64::min);
        // The direction at a small distance tells tangent curves apart, or that at a larger one
        // if they are very close to each other.
        for step in [1e-3, 1e-2, 1e-1] {
            for (angle, current) in around.iter_mut() {
                let curve = &edges[current.edge].curve;
                *angle = drawing.departure(curve, current.reversed, step * shortest);
            }
            around.sort_by(|a, b| a.0.total_cmp(&b.0));
            let last = around[around.len() - 1].0 - TAU;
            let before = std::iter::once(last).chain(around.iter().map(|other| other.0));
            if before.zip(around.iter()).all(|(a, b)| b.0 - a > 1e-3) {
                break;
            }
        }
    }
    let mut visited: HashSet<(usize, bool)> = HashSet::default();
    let mut cycles = Vec::new();
    for first in uses {
        if visited.contains(&(first.edge, first.reversed)) {
            continue;
        }
        let mut cycle = Vec::new();
        let mut current = first;
        loop {
            if !visited.insert((current.edge, current.reversed)) {
                return Err("intersecting edges".to_owned());
            }
            cycle.push(current);
            let around = &leaving[&end(current, 1)];
            let is_back =
                |(_, e): &(f64, EdgeUse)| (e.edge, e.reversed) == (current.edge, !current.reversed);
            let position = around.iter().position(is_back).expect("it leaves here");
            current = around[(position + around.len() - 1) % around.len()].1;
            if (current.edge, current.reversed) == (first.edge, first.reversed) {
                break;
            }
        }
        cycles.push(cycle);
    }
    Ok(cycles)
}

/// Points on the left side of some lines that are far from them, beginning with the furthest.
fn interior_points(drawing: &Drawing, lines: &[(usize, bool)]) -> Vec<Point> {
    let [low, high] = drawing.extent();
    let size = length2(sub2(high, low));
    let stride = lines.len().div_ceil(24);
    let candidates = lines.iter().step_by(stride).flat_map(|&(line, reversed)| {
        let count = drawing.lines[line].path.len() - 1;
        let pieces = [count / 2, count / 5];
        // From a circle, the ways to the other side all have the same middle.
        let shares = [0.5, 0.3];
        let ways = pieces
            .into_iter()
            .flat_map(move |piece| shares.map(|share| (piece, share)));
        ways.map(move |(piece, share)| {
            let (direction, start) = drawing.piece(line, piece);
            let sign = if reversed { -1.0 } else { 1.0 };
            let factor = sign * size / length2(direction);
            // A line through a corner can miss both lines that end there.
            let tilts = [0.0, 0.0137, -0.0371, 0.0893];
            let (end, hits) = tilts.into_iter().find_map(|tilt| {
                let mut end = [
                    start[0] + factor * (tilt * direction[0] - direction[1]),
                    start[1] + factor * (tilt * direction[1] + direction[0]),
                ];
                for (i, limits) in drawing.limits.into_iter().enumerate() {
                    if let Some([low, high]) = limits {
                        // Lines often run along the limits.
                        end[i] = start[i] + 0.9973 * (end[i].clamp(low, high) - start[i]);
                    }
                }
                Some((end, drawing.hits(start, end)?))
            })?;
            let reach = share * hits.first().map_or(1.0, |hit| hit.position);
            let position = [0, 1].map(|i| start[i] + reach * (end[i] - start[i]));
            let point = drawing.point(position);
            let distances = drawing.lines.iter().flat_map(|line| {
                let ends = line.points.windows(2);
                ends.map(|ends| segment_distance(point, ends[0], ends[1]))
            });
            Some((distances.fold(f64::INFINITY, f64::min), point))
        })
    });
    let mut candidates: Vec<(f64, Point)> = candidates.flatten().collect();
    candidates.sort_by(|a, b| b.0.total_cmp(&a.0));
    let furthest = candidates.first().map_or(0.0, |candidate| candidate.0);
    let far = candidates.into_iter();
    let far = far.take_while(|&(distance, _)| distance >= 0.3 * furthest);
    far.take(8).map(|(_, point)| point).collect()
}

/// The direction in which two surfaces intersect, if it is well defined.
pub(crate) fn common_direction(a: Point, b: Point) -> Option<Point> {
    let direction = cross(a, b);
    (norm(direction) > 1e-5).then(|| unit(direction)).flatten()
}
