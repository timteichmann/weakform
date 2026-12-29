//! Bodies that a plane model with an axis stands for.
//!
//! The model has the coordinates `r` and `z`. The body is what they leave behind on their way
//! around the axis `z`, from the direction `-y` over `x` and `y` to an angle.

use std::collections::HashMap;

use weakform_mesh::{BoundaryFacet, BoundaryId, DomainId, Mesh, Point};
use weakform_render::{InnerFace, Side};

use super::{
    NO_BOUNDARY, Nodes, Plot, Sample, Surface, between, border, cells_of, clip, middle, quadratic,
    subdivide,
};

/// What the angle in degrees can be.
pub(super) const ANGLES: std::ops::RangeInclusive<f64> = 1.0..=360.0;
/// Where the body begins, in degrees around the axis from `x`. With three quarters of it,
/// the usual view shows what is inside.
const START: f64 = 270.0;
/// The largest angle between two positions around the axis, in degrees.
const STEP: f64 = 5.0;
/// The angle between streamlines in a full body, in degrees.
const LINE_STEP: f64 = 45.0;

/// A triangle in the plane of the model.
type Piece = ([Sample; 3], [Side; 3]);

pub(super) fn is_full(angle: f64) -> bool {
    angle >= *ANGLES.end()
}

/// Moves a point around the axis, together with its vector.
fn turned_point([r, z, _]: Point, degrees: f64) -> Point {
    let (sin, cos) = degrees.to_radians().sin_cos();
    [r * cos, r * sin, z]
}

fn turned(sample: Sample, degrees: f64) -> Sample {
    Sample {
        origin: turned_point(sample.origin, degrees),
        position: turned_point(sample.position, degrees),
        vector: turned_point(sample.vector, degrees),
        ..sample
    }
}

/// The largest distance from the axis.
fn radius(mesh: &Mesh) -> f64 {
    let distances = mesh.vertices().iter().map(|vertex| vertex[0].abs());
    distances.fold(0.0, f64::max)
}

/// The largest size of the full body along an axis.
pub(super) fn size(mesh: &Mesh) -> f64 {
    super::extent(mesh)[1].max(2.0 * radius(mesh))
}

/// Moves a line around the axis. `rings` tells how the paths of its ends are drawn.
fn sweep(
    [a, b]: [Sample; 2],
    rings: [Side; 2],
    (angle, thin): (f64, f64),
    add: &mut impl FnMut([Sample; 3], [Side; 3]),
) {
    let steps = (angle / STEP).ceil();
    let is_apart = [a, b].map(|sample| sample.origin[0].abs() > thin);
    let at = |step: usize| {
        let degrees = START + angle * step as f64 / steps;
        [turned(a, degrees), turned(b, degrees)]
    };
    let mut last = at(0);
    for step in 1..=steps as usize {
        let next = at(step);
        // Ends on the axis stay where they are.
        if is_apart[1] {
            let sides = [rings[1], Side::Hidden, Side::Hidden];
            add([last[0], last[1], next[1]], sides);
        }
        if is_apart[0] {
            let sides = [Side::Hidden, rings[0], Side::Hidden];
            add([last[0], next[1], next[0]], sides);
        }
        last = next;
    }
}

/// The section with a plane across the axis.
fn level_section(
    pieces: &[Piece],
    height: f64,
    place: (f64, f64),
    add: &mut impl FnMut([Sample; 3], [Side; 3]),
) {
    for (corners, sides) in pieces {
        let heights = corners.map(|corner| corner.origin[1] - height);
        let crossings = (0..3).filter_map(|i| {
            let next = (i + 1) % 3;
            let (start, end) = (heights[i], heights[next]);
            ((start > 0.0) != (end > 0.0)).then(|| {
                let point = between(corners[i], corners[next], start / (start - end));
                (point, sides[(i + 2) % 3])
            })
        });
        let ends: Vec<(Sample, Side)> = crossings.collect();
        if let [(a, first), (b, second)] = ends[..] {
            sweep([a, b], [first, second], place, add);
        }
    }
}

/// The section with the plane where `x`, or `y` for the axis 1, has a value.
///
/// A point at the distance `r` from the axis gets there after an angle whose cosine is
/// `position/r`, so each triangle of the model turns into two in the plane.
fn upright_section(
    pieces: &[Piece],
    (axis, position): (usize, f64),
    (angle, thin): (f64, f64),
    add: &mut impl FnMut([Sample; 3], [Side; 3]),
) {
    let normal = 90.0 * axis as f64;
    let start = START - normal;
    for sign in [1.0, -1.0] {
        // The parts of the body between 0 and 180 degrees from the normal of the plane, to
        // one side of it.
        let mut parts = Vec::new();
        if is_full(angle) {
            parts.push([0.0, 180.0]);
        } else {
            for turn in -2..=2 {
                let first = start + 360.0 * f64::from(turn);
                let ends = [sign * first, sign * (first + angle)];
                let low = ends[0].min(ends[1]).max(0.0);
                let high = ends[0].max(ends[1]).min(180.0);
                if high - low > 1e-6 {
                    parts.push([low, high]);
                }
            }
        }
        for [low, high] in parts {
            // Limits of the distance `r`: what is positive for `a + b*r` does not get there.
            let mut limits = vec![[position.abs(), -1.0]];
            if low > 0.0 {
                limits.push([position, -low.to_radians().cos()]);
            }
            if high < 180.0 {
                limits.push([-position, high.to_radians().cos()]);
            }
            for (corners, sides) in pieces {
                let mut rest = vec![(*corners, *sides)];
                for [a, b] in &limits {
                    let mut kept = Vec::new();
                    for (corners, sides) in rest {
                        let height = |sample: &Sample| a + b * sample.origin[0];
                        clip(corners, sides, &height, &mut |corners, sides| {
                            kept.push((corners, sides));
                        });
                    }
                    rest = kept;
                }
                for (corners, mut sides) in rest {
                    // Both halves of the section meet at the smallest distance.
                    let is_first = corners
                        .map(|corner| corner.origin[0] <= position.abs() * (1.0 + 1e-9) + thin);
                    for (i, side) in sides.iter_mut().enumerate() {
                        if is_first[(i + 1) % 3] && is_first[(i + 2) % 3] {
                            *side = Side::Hidden;
                        }
                    }
                    let corners = corners.map(|corner| {
                        let r = corner.origin[0];
                        let away = match r > thin {
                            true => (position / r).clamp(-1.0, 1.0).acos().to_degrees(),
                            false => 90.0,
                        };
                        turned(corner, normal + sign * away)
                    });
                    add(corners, sides);
                }
            }
        }
    }
}

impl Plot {
    /// Adds the body that a domain of a plane model stands for.
    pub(super) fn add_revolved(
        &self,
        nodes: &Nodes<'_>,
        domain: DomainId,
        angle: f64,
        surface: &mut Surface,
    ) {
        let mesh = nodes.mesh;
        let is_whole = self.is_whole(domain);
        let angle = if is_whole { *ANGLES.end() } else { angle };
        let thin = 1e-9 * radius(mesh);
        let (parts, pieces_per_side) = match cells_of(mesh, domain).count() {
            0..5_000 => (2, 4),
            5_000..20_000 => (1, 2),
            _ => (1, 1),
        };
        let pieces = pieces(nodes, domain, pieces_per_side);
        self.add_outside(nodes, domain, (angle, thin, parts), surface);

        let height = self.height(Some(domain));
        if !is_full(angle) {
            // The ends of a half are in the same plane, and a section through the axis may
            // continue an end.
            let is_cut = |cut: super::Cut| cut.axis < 2 && cut.position.abs() <= thin;
            let is_even = (angle - 180.0).abs() < 1e-9 || self.cut.is_some_and(is_cut);
            let mut add = |corners: [Sample; 3], sides: [Side; 3]| {
                surface.add(corners, sides, (NO_BOUNDARY, domain));
            };
            for degrees in [START, START + angle] {
                for (corners, sides) in &pieces {
                    let mut sides = *sides;
                    let is_on_axis = corners.map(|corner| corner.origin[0].abs() <= thin);
                    for (i, side) in sides.iter_mut().enumerate() {
                        if is_even && is_on_axis[(i + 1) % 3] && is_on_axis[(i + 2) % 3] {
                            *side = Side::Hidden;
                        }
                    }
                    let corners = corners.map(|corner| turned(corner, degrees));
                    match &height {
                        Some(height) => clip(corners, sides, height, &mut add),
                        None => add(corners, sides),
                    }
                }
            }
        }
        if let Some(cut) = self.cut.filter(|_| !is_whole) {
            let mut add = |corners: [Sample; 3], sides: [Side; 3]| {
                surface.add(corners, sides, (NO_BOUNDARY, domain));
            };
            match cut.axis {
                2 => level_section(&pieces, cut.position, (angle, thin), &mut add),
                axis => {
                    let plane = (axis, cut.position);
                    upright_section(&pieces, plane, (angle, thin), &mut add);
                }
            }
        }
    }

    /// Adds the faces that the sides of a domain turn into.
    fn add_outside(
        &self,
        nodes: &Nodes<'_>,
        domain: DomainId,
        (angle, thin, parts): (f64, f64, usize),
        surface: &mut Surface,
    ) {
        let mesh = nodes.mesh;
        let faces: HashMap<(usize, usize), BoundaryId> = mesh
            .boundary_facets()
            .iter()
            .flat_map(|f| mesh.facet_sides(f).map(move |side| (side, f.boundary)))
            .collect();
        // The faces that meet at each vertex.
        let mut meeting: HashMap<usize, Vec<Option<BoundaryId>>> = HashMap::new();
        let mut lines = Vec::new();
        for cell in cells_of(mesh, domain) {
            for side in 0..3 {
                let neighbor = mesh.neighbor(cell, side);
                let is_hidden = neighbor.is_some_and(|other| self.is_covered(mesh, cell, other));
                let is_within = neighbor.is_some_and(|other| mesh.cell_domain(other) == domain);
                let face = faces.get(&(cell, side)).copied();
                if is_within && face.is_none() {
                    continue;
                }
                let line = border(mesh, cell, side);
                if !is_within {
                    for end in [line[0], line[2]] {
                        meeting.entry(end).or_default().push(face);
                    }
                }
                let is_visible = !is_within && (!is_hidden || self.deformation.is_some());
                // Both sides are the same face.
                let is_inner = is_hidden && neighbor.is_some_and(|other| cell < other);
                let own = [cell, neighbor.unwrap_or(cell)];
                let own = own.map(|cell| mesh.cell_domain(cell).0 as u32);
                lines.push((line, face, is_visible, is_inner.then_some(own)));
            }
        }
        let height = self.height(Some(domain));
        for ([start, middle, end], face, is_visible, inner) in lines {
            let tag = face.map_or(NO_BOUNDARY, |face| face.0 as u32);
            let nodes_of_line = [start, end, middle];
            let known = nodes_of_line.map(|node| nodes.color[node]);
            let place = |part: usize| {
                let x = part as f64 / parts as f64;
                let weights = nodes_of_line.into_iter().zip(quadratic(&[1.0 - x, x]));
                let mut sample = nodes.combine(&weights.collect::<Vec<_>>());
                // Between the nodes, a parabola can exceed the values that occur.
                let low = known.into_iter().fold(f64::INFINITY, f64::min);
                let high = known.into_iter().fold(f64::NEG_INFINITY, f64::max);
                if low <= high {
                    sample.value = sample.value.clamp(low, high);
                }
                sample
            };
            let ring = |part: usize| {
                let node = match part {
                    0 => start,
                    _ if part == parts => end,
                    _ => return Side::Hidden,
                };
                let faces = meeting.get(&node).map_or(&[][..], Vec::as_slice);
                match faces.iter().all(|face| *face == faces[0]) {
                    true => Side::Mesh,
                    false => Side::Outline,
                }
            };
            for part in 0..parts {
                let ends = [part, part + 1];
                let (line, rings) = (ends.map(place), ends.map(ring));
                let cut = |add: &mut dyn FnMut([Sample; 3], [Side; 3])| {
                    sweep(
                        line,
                        rings,
                        (angle, thin),
                        &mut |corners, sides| match &height {
                            Some(height) => clip(corners, sides, height, &mut |c, s| add(c, s)),
                            None => add(corners, sides),
                        },
                    );
                };
                if is_visible {
                    cut(&mut |corners, sides| surface.add(corners, sides, (tag, domain)));
                }
                if let Some(parts) = inner {
                    cut(&mut |corners, _| {
                        surface.inner.push(InnerFace {
                            corners: corners.map(|sample| sample.position),
                            tag,
                            parts,
                        });
                    });
                }
            }
        }
    }

    /// Repeats lines in the plane of the model around the axis, without what is cut away.
    pub(super) fn revolved_lines(
        &self,
        lines: &[Vec<(Point, f64)>],
        angle: f64,
    ) -> Vec<Vec<(Point, f64)>> {
        let places: Vec<f64> = match is_full(angle) {
            true => (0..8).map(|i| START + LINE_STEP * f64::from(i)).collect(),
            false => vec![START, START + angle],
        };
        let mut result = Vec::new();
        for degrees in places {
            for line in lines {
                let line = line.iter();
                let line: Vec<(Point, f64)> = line
                    .map(|(point, value)| (turned_point(*point, degrees), *value))
                    .collect();
                let parts = line.chunk_by(|a, b| self.hides(a.0) == self.hides(b.0));
                let parts = parts.filter(|part| !self.hides(part[0].0));
                result.extend(parts.map(<[_]>::to_vec));
            }
        }
        result
    }

    /// A visible point of the face that a boundary of the model turns into.
    pub(super) fn revolved_middle(
        &self,
        mesh: &Mesh,
        boundary: BoundaryId,
        angle: f64,
    ) -> Option<Point> {
        let is_shown = |facet: &BoundaryFacet, _| self.shown_beside(mesh, facet).next().is_some();
        let is_beside_whole = |facet: &BoundaryFacet, _| {
            let mut domains = self.shown_beside(mesh, facet);
            domains.any(|domain| self.is_whole(domain))
        };
        let whole = middle(mesh, boundary, &is_beside_whole);
        let point = whole.or_else(|| middle(mesh, boundary, &is_shown))?;
        if point[0].abs() <= 1e-9 * radius(mesh) {
            return None;
        }
        let angle = whole.map_or(angle, |_| *ANGLES.end());
        let steps = (angle / LINE_STEP).ceil() as usize;
        let places = (0..=steps).map(|step| START + angle * step as f64 / steps as f64);
        let mut points = places.map(|degrees| turned_point(point, degrees));
        points.find(|point| whole.is_some() || !self.hides(*point))
    }
}

/// The triangles of a domain, divided further so that curved sides look round.
fn pieces(nodes: &Nodes<'_>, domain: DomainId, parts: usize) -> Vec<Piece> {
    let mesh = nodes.mesh;
    let mut pieces = Vec::new();
    for cell in cells_of(mesh, domain) {
        let sides = super::sides_in_plane(mesh, cell);
        let own = nodes.of_cell(cell);
        let own = std::array::from_fn(|i| own[i]);
        subdivide(nodes, own, sides, parts, &mut |corners, sides| {
            pieces.push((corners, sides));
        });
    }
    pieces
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::plot::{Cut, Cutaway, mesh_scene};
    use weakform_mesh::rectangle_mesh;

    #[test]
    fn sections_of_revolved_bodies_are_closed() {
        // A cylinder with the radius 2 and the height 3
        let mesh = rectangle_mesh([0.0, 0.0], [2.0, 3.0], [3, 4]);
        // Its polygon around the axis, for a sector of a whole number of steps
        let sector = |angle: f64| {
            let step = STEP.to_radians();
            angle / STEP * 2.0 * step.sin()
        };
        let long = 3.0_f64.sqrt();
        let cuts = [
            (360.0, None, 0.0),
            (90.0, None, 12.0),
            // Halves on both sides of the point that is closest to the axis
            (360.0, Some((0, -1.0)), 3.0 * 2.0 * long),
            (360.0, Some((1, 0.0)), 12.0),
            // One of them, and both ends, of which the plane cuts one
            (270.0, Some((1, -1.0)), 3.0 * long + 3.0 + 6.0),
            // From 270 to 390 degrees, the plane reaches from y = -sqrt(3) to the end, where y is
            // 1/sqrt(3). What is left of the first end is its line on the axis, that of the
            // second one ends at the plane.
            (
                120.0,
                Some((0, 1.0)),
                3.0 * (long + 1.0 / long) + 3.0 * (2.0 - 2.0 / long),
            ),
            (360.0, Some((2, 1.3)), sector(360.0)),
            (200.0, Some((2, 1.3)), sector(200.0) + 2.0 * 2.0 * 1.3),
        ];
        for (angle, cut, expected) in cuts {
            let cut = cut.map(|(axis, position)| Cut {
                axis,
                position,
                is_flipped: false,
            });
            let cutaway = Cutaway {
                cut,
                revolution: Some(angle),
                ..Cutaway::default()
            };
            let scene = mesh_scene(&mesh, "", &["r", "z"], cutaway);
            let flat = scene.triangles.iter().filter(|t| t.tag == NO_BOUNDARY);
            let areas = flat.map(|triangle| {
                let [a, b, c] = triangle.corners;
                let edge = |p: Point| [0, 1, 2].map(|i| p[i] - a[i]);
                let (u, v) = (edge(b), edge(c));
                let normal = [(1, 2), (2, 0), (0, 1)].map(|(i, j)| u[i] * v[j] - u[j] * v[i]);
                normal.iter().map(|x| x * x).sum::<f64>().sqrt() / 2.0
            });
            let area: f64 = areas.sum();
            assert!(
                (area - expected).abs() < 1e-9,
                "{angle} {cut:?}: {area}, not {expected}"
            );
        }
    }
}
