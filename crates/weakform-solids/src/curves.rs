//! Searches along curves.

use weakform_geometry::Curve;
use weakform_geometry::vector::{Point, distance, dot, sub};

/// Number of straight pieces that stand for a curve in rough searches.
const PIECES: usize = 32;

pub(crate) fn parameters(curve: &Curve) -> impl Iterator<Item = f64> + Clone + use<> {
    let count = match curve {
        Curve::Line { .. } => 1,
        _ => PIECES,
    };
    (0..=count).map(move |i| i as f64 / count as f64)
}

pub(crate) fn samples(curve: &Curve) -> Vec<Point> {
    parameters(curve).map(|t| curve.point(t)).collect()
}

/// The parameter of the closest point of a curve, with its distance.
pub(crate) fn closest(curve: &Curve, point: Point) -> (f64, f64) {
    let gap = |t: f64| distance(curve.point(t), point);
    let refine = |start: (f64, f64)| {
        let mut best = start;
        for _ in 0..30 {
            let [position, slope, _] = curve.evaluate(best.0);
            let step = dot(sub(point, position), slope) / dot(slope, slope);
            let mut factor = 1.0;
            let next = loop {
                let t = (best.0 + factor * step).clamp(0.0, 1.0);
                let next = (t, gap(t));
                if next.1 < best.1 || factor < 1e-3 {
                    break next;
                }
                factor *= 0.5;
            };
            if next.1 >= best.1 {
                break;
            }
            best = next;
        }
        best
    };
    let best = parameters(curve)
        .map(|t| (t, gap(t)))
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .expect("there are always samples");
    let found = refine(best);
    if best.0 > 0.0 && best.0 < 1.0 {
        return found;
    }
    // The ends of closed curves are at the same place, but the search stops there.
    let other = refine((1.0 - best.0, gap(1.0 - best.0)));
    if other.1 < found.1 { other } else { found }
}

/// A box that contains some points.
#[derive(Clone, Copy)]
pub(crate) struct Bounds {
    pub low: Point,
    pub high: Point,
}

impl Bounds {
    pub fn new<'a>(points: impl Iterator<Item = &'a Point> + Clone, margin: f64) -> Self {
        let fold = |start: f64, choose: fn(f64, f64) -> f64, margin: f64| {
            std::array::from_fn(|i| points.clone().map(|p| p[i]).fold(start, choose) + margin)
        };
        Bounds {
            low: fold(f64::INFINITY, f64::min, -margin),
            high: fold(f64::NEG_INFINITY, f64::max, margin),
        }
    }

    pub fn of_curve(curve: &Curve, margin: f64) -> Self {
        let points = samples(curve);
        let steps = points.windows(2).map(|p| distance(p[0], p[1]));
        // Curved pieces extend beyond their end points, but only by a small part.
        let bulge = match curve {
            Curve::Line { .. } => 0.0,
            _ => 0.25 * steps.fold(0.0, f64::max),
        };
        Bounds::new(points.iter(), margin + bulge)
    }

    pub fn overlaps(&self, other: &Bounds) -> bool {
        (0..3).all(|i| self.low[i] <= other.high[i] && other.low[i] <= self.high[i])
    }

    pub fn contains(&self, point: Point) -> bool {
        (0..3).all(|i| self.low[i] <= point[i] && point[i] <= self.high[i])
    }
}

/// Parameters of the points where two curves cross or touch in a single point.
pub(crate) fn crossings(a: &Curve, b: &Curve, tolerance: f64) -> Vec<[f64; 2]> {
    let gap = |s: f64, t: f64| distance(a.point(s), b.point(t));
    let pieces = |curve: &Curve| -> Vec<(f64, f64, Bounds)> {
        let ends: Vec<f64> = parameters(curve).collect();
        ends.windows(2)
            .map(|t| {
                let points = [curve.point(t[0]), curve.point(t[1])];
                let margin = match curve {
                    Curve::Line { .. } => tolerance,
                    _ => tolerance + 0.25 * distance(points[0], points[1]),
                };
                (t[0], t[1], Bounds::new(points.iter(), margin))
            })
            .collect()
    };
    let (first, second) = (pieces(a), pieces(b));
    let mut found: Vec<[f64; 2]> = Vec::new();
    for (s0, s1, box_a) in &first {
        for (t0, t1, box_b) in &second {
            if !box_a.overlaps(box_b) {
                continue;
            }
            let (mut s, mut t) = ((s0 + s1) / 2.0, (t0 + t1) / 2.0);
            for _ in 0..30 {
                let ([p, u, _], [q, v, _]) = (a.evaluate(s), b.evaluate(t));
                let offset = sub(q, p);
                let (uu, uv, vv) = (dot(u, u), dot(u, v), dot(v, v));
                let (fu, fv) = (dot(offset, u), dot(offset, v));
                // A slight damping copes with parallel curves.
                let determinant = uu * vv * (1.0 + 1e-9) - uv * uv;
                let step = [
                    (fu * vv - fv * uv) / determinant,
                    (fu * uv - fv * uu) / determinant,
                ];
                let next = [
                    (s + step[0].clamp(-0.1, 0.1)).clamp(0.0, 1.0),
                    (t + step[1].clamp(-0.1, 0.1)).clamp(0.0, 1.0),
                ];
                let change = (next[0] - s).abs() + (next[1] - t).abs();
                [s, t] = next;
                if change < 1e-14 {
                    break;
                }
            }
            if gap(s, t) > tolerance {
                continue;
            }
            // Where curves run along each other, their ends matter instead.
            let leaves = [-0.02, 0.02].iter().any(|shift| {
                let nearby = a.point((s + shift).clamp(0.0, 1.0));
                closest(b, nearby).1 > tolerance
            });
            let is_new =
                |&[other, _]: &[f64; 2]| distance(a.point(other), a.point(s)) > 10.0 * tolerance;
            if leaves && found.iter().all(is_new) {
                found.push([s, t]);
            }
        }
    }
    found
}

/// The part of a curve between two parameters.
pub(crate) fn portion(curve: &Curve, from: f64, to: f64) -> Curve {
    match curve {
        Curve::Line { .. } => Curve::Line {
            start: curve.point(from),
            end: curve.point(to),
        },
        Curve::Arc {
            center,
            x,
            y,
            start_angle,
            sweep,
        } => Curve::Arc {
            center: *center,
            x: *x,
            y: *y,
            start_angle: start_angle + from * sweep,
            sweep: (to - from) * sweep,
        },
        Curve::OnSurface { chart, start, end } => {
            let at = |t: f64| [0, 1].map(|i| start[i] * (1.0 - t) + end[i] * t);
            Curve::OnSurface {
                chart: chart.clone(),
                start: at(from),
                end: at(to),
            }
        }
        Curve::Spline { curve, start, end } => Curve::Spline {
            curve: curve.clone(),
            start: start + from * (end - start),
            end: start + to * (end - start),
        },
    }
}
