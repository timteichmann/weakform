//! Meshes of solids that result from moving a planar mesh.
//!
//! The order of the vertices tells how prisms are divided into tetrahedra.

use weakform_geometry::hash::HashMap;

use crate::{Mesh, Point, facet_vertices, signed_volume};

/// A part of an extruded solid between two heights.
#[derive(Clone, Debug)]
pub struct Layer {
    /// Becomes part of the names of boundaries, if there is any.
    pub name: Option<String>,
    pub thickness: f64,
    /// Number of cells across the layer.
    pub divisions: usize,
    /// For each domain of the planar mesh, the name of the domain above it, or
    /// nothing where the layer is empty.
    pub domains: Vec<Option<String>>,
}

/// Moves a planar mesh along the third axis, through one layer after another.
///
/// Boundaries at the sides are named after those of the planar mesh. Those at
/// both ends of a layer are `bottom` and `top` where nothing continues there. The
/// name of a layer and an underscore precede all of them. Domains with the same
/// name in different layers become one.
///
/// # Panics
/// If a layer has no thickness or no divisions.
pub fn extrude(base: &Mesh, layers: &[Layer]) -> Mesh {
    let mut heights = vec![0.0];
    let mut steps = Vec::new();
    for (index, layer) in layers.iter().enumerate() {
        assert!(layer.thickness > 0.0 && layer.divisions > 0);
        let start = *heights.last().expect("it is never empty");
        for step in 1..=layer.divisions {
            heights.push(start + layer.thickness * step as f64 / layer.divisions as f64);
            steps.push(index);
        }
    }
    let height = |level: f64| {
        let (low, high) = (level.floor(), level.ceil());
        (heights[low as usize] + heights[high as usize]) / 2.0
    };
    let sweep = Sweep {
        base,
        layers,
        steps: &steps,
        is_closed: false,
        ends: ["bottom", "top"],
    };
    let position = |[x, y, _]: Point, level: f64| [x, y, height(level)];
    sweep.build(&|_| false, &position, base.is_curved())
}

/// Turns a planar mesh around its second axis, which becomes the third one.
///
/// Boundaries keep their names, except for those on the axis, which vanish.
/// Unless the angle is that of a full turn, there are the ends `start` and `end`.
///
/// # Panics
/// If points have a negative first coordinate, the angle is not between zero and
/// a full turn, or a division covers half a turn or more.
pub fn revolve(base: &Mesh, angle: f64, divisions: usize) -> Mesh {
    let full = std::f64::consts::TAU;
    assert!(angle > 0.0 && angle <= full * (1.0 + 1e-12));
    assert!(angle / (divisions as f64) < 0.499 * full);
    let largest = base.vertices().iter().fold(0.0, |a: f64, p| a.max(p[0]));
    let is_on_axis = |vertex: usize| {
        let radius = base.vertices()[vertex][0];
        assert!(
            radius > -1e-9 * largest,
            "points must not be beyond the axis"
        );
        radius <= 1e-9 * largest
    };
    let names = base.domain_names().iter().cloned().map(Some).collect();
    let layer = Layer {
        name: None,
        thickness: angle,
        divisions,
        domains: names,
    };
    let sweep = Sweep {
        base,
        layers: &[layer],
        steps: &vec![0; divisions],
        is_closed: angle >= full * (1.0 - 1e-12),
        ends: ["start", "end"],
    };
    let position = |[radius, height, _]: Point, level: f64| {
        let (sin, cos) = (angle * level / divisions as f64).sin_cos();
        [radius * cos, radius * sin, height]
    };
    sweep.build(&is_on_axis, &position, true)
}

struct Sweep<'a> {
    base: &'a Mesh,
    layers: &'a [Layer],
    /// The layer of each step.
    steps: &'a [usize],
    /// Whether the last level is the first one.
    is_closed: bool,
    /// Names of the boundaries at the first and last level.
    ends: [&'static str; 2],
}

/// Names in the order in which they are first used.
#[derive(Default)]
struct Register(Vec<String>);

impl Register {
    fn index(&mut self, name: String) -> usize {
        let known = self.0.iter().position(|other| *other == name);
        known.unwrap_or_else(|| {
            self.0.push(name);
            self.0.len() - 1
        })
    }
}

fn sorted<const N: usize>(mut values: [usize; N]) -> [usize; N] {
    values.sort_unstable();
    values
}

impl Sweep<'_> {
    /// `is_fixed` tells which vertices do not move, `position` where a point of
    /// the planar mesh is at a level, and `is_curved` whether edges may be bent.
    fn build(
        &self,
        is_fixed: &dyn Fn(usize) -> bool,
        position: &dyn Fn(Point, f64) -> Point,
        is_curved: bool,
    ) -> Mesh {
        let base = self.base;
        let fixed: Vec<bool> = (0..base.vertices().len()).map(is_fixed).collect();
        let level_count = self.steps.len();
        // Diagonals of the sides go from low to high along this direction, which makes
        // them the same on sides that are moved copies of each other.
        let height = |v: usize| base.vertices()[v][0] + 0.7391 * base.vertices()[v][1];
        let is_ordered = |a: usize, b: usize| (height(a), a) <= (height(b), b);
        let ordered = |[a, b]: [usize; 2]| if is_ordered(a, b) { [a, b] } else { [b, a] };
        // Each vertex of the result belongs to a vertex of the base and a level.
        let mut indices: HashMap<(usize, usize), usize> = HashMap::default();
        let mut origins: Vec<(usize, usize)> = Vec::new();
        let mut vertex = |v: usize, level: usize| {
            let is_first = fixed[v] || self.is_closed && level == level_count;
            let key = (v, if is_first { 0 } else { level });
            *indices.entry(key).or_insert_with(|| {
                origins.push(key);
                origins.len() - 1
            })
        };

        let domain_at = |cell: usize, step: Option<usize>| -> Option<&String> {
            let layer = &self.layers[self.steps[step?]];
            layer.domains[base.cell_domain(cell).0].as_ref()
        };
        let label = |step: usize, name: &str| match &self.layers[self.steps[step]].name {
            Some(layer) => format!("{layer}_{name}"),
            None => name.to_owned(),
        };
        let mut domain_names = Register::default();
        let mut boundary_names = Register::default();
        let mut cells: Vec<[usize; 4]> = Vec::new();
        let mut domains = Vec::new();
        // Middles of edges, given by a point of the base and a level.
        let mut middles: HashMap<[usize; 2], (Point, f64)> = HashMap::default();
        let mut faces: HashMap<[usize; 3], usize> = HashMap::default();

        for cell in 0..base.cell_count() {
            let corners = base.cell_vertices(cell);
            let mut corners = [corners[0], corners[1], corners[2]];
            // Neighbors agree on the diagonals because of the common order.
            corners.sort_by(|&a, &b| height(a).total_cmp(&height(b)).then(a.cmp(&b)));
            for step in 0..level_count {
                let Some(name) = domain_at(cell, Some(step)) else {
                    continue;
                };
                let domain = domain_names.index(name.clone());
                let [low, high] = [step, step + 1].map(|level| corners.map(|v| vertex(v, level)));
                let candidates = [
                    [low[0], low[1], low[2], high[2]],
                    [low[0], low[1], high[1], high[2]],
                    [low[0], high[0], high[1], high[2]],
                ];
                // At the axis, some of them have no volume.
                let is_solid = |c: &&[usize; 4]| c[0] != c[1] && c[1] != c[2] && c[2] != c[3];
                for candidate in candidates.iter().filter(is_solid) {
                    cells.push(*candidate);
                    domains.push(domain);
                }
                // The bottom and the top, where nothing follows.
                let is_first = step == 0 && !self.is_closed;
                let below = step.checked_sub(1);
                let above = Some(step + 1).filter(|&next| next < level_count);
                let is_last = step + 1 == level_count && !self.is_closed;
                let exposed = [
                    (
                        is_first || step > 0 && domain_at(cell, below).is_none(),
                        low,
                    ),
                    (
                        is_last || above.is_some() && domain_at(cell, above).is_none(),
                        high,
                    ),
                ];
                for ((is_exposed, face), end) in exposed.into_iter().zip(self.ends) {
                    if is_exposed {
                        faces.insert(sorted(face), boundary_names.index(label(step, end)));
                    }
                }
            }
        }

        // Faces at the sides.
        for facet in base.boundary_facets() {
            let ends = facet_vertices(2, facet.facet);
            let ends = ordered([0, 1].map(|i| base.cell_vertices(facet.cell)[ends[i]]));
            let name = &base.boundary_names()[facet.boundary.0];
            for step in 0..level_count {
                let sides = base.facet_sides(facet);
                let mut domains: Vec<Option<&String>> =
                    sides.map(|(cell, _)| domain_at(cell, Some(step))).collect();
                // Curves within a domain, or where there is none, are not visible.
                let count = domains.len();
                domains.dedup();
                if domains == [None] || count == 2 && domains.len() == 1 {
                    continue;
                }
                let [low, high] = [step, step + 1].map(|level| ends.map(|v| vertex(v, level)));
                let halves = [[low[0], low[1], high[1]], [low[0], high[0], high[1]]];
                for face in halves {
                    if face[0] != face[1] && face[1] != face[2] {
                        let boundary = boundary_names.index(label(step, name));
                        faces.insert(sorted(face), boundary);
                    }
                }
            }
        }

        if is_curved {
            for (edge, &ends) in base.edges().iter().enumerate() {
                let [a, b] = ordered(ends);
                let middle = base.edge_middle(edge);
                for level in 0..=level_count {
                    let ends = [a, b].map(|v| vertex(v, level));
                    middles.insert(sorted(ends), (middle, level as f64));
                    // Edges to a point on the axis stay within their level.
                    if level < level_count && !fixed[a] && !fixed[b] {
                        let ends = [vertex(a, level), vertex(b, level + 1)];
                        middles.insert(sorted(ends), (middle, level as f64 + 0.5));
                    }
                }
            }
            let moving = base
                .vertices()
                .iter()
                .enumerate()
                .filter(|&(v, _)| !fixed[v]);
            for (v, &point) in moving {
                for level in 0..level_count {
                    let ends = [level, level + 1].map(|level| vertex(v, level));
                    middles.insert(sorted(ends), (point, level as f64 + 0.5));
                }
            }
        }

        let points: Vec<Point> = origins
            .iter()
            .map(|&(v, level)| position(base.vertices()[v], level as f64))
            .collect();
        for cell in &mut cells {
            if signed_volume(cell.map(|v| points[v])) < 0.0 {
                cell.swap(1, 2);
            }
        }
        // Points of layers that are empty everywhere are not needed.
        let mut numbers = vec![usize::MAX; points.len()];
        let mut used = Vec::new();
        for v in cells.iter_mut().flatten() {
            if numbers[*v] == usize::MAX {
                numbers[*v] = used.len();
                used.push(points[*v]);
            }
            *v = numbers[*v];
        }
        let renumbered = |vertices: &[usize]| vertices.iter().all(|&v| numbers[v] != usize::MAX);
        let faces: HashMap<[usize; 3], usize> = faces
            .into_iter()
            .filter(|(face, _)| renumbered(face))
            .map(|(face, boundary)| (sorted(face.map(|v| numbers[v])), boundary))
            .collect();
        let mut mesh = Mesh::new(used, cells, boundary_names.0, |face| {
            faces.get(&[face[0], face[1], face[2]]).copied()
        });
        let middles = middles
            .into_iter()
            .filter(|(ends, _)| renumbered(ends))
            .map(|(ends, (point, level))| {
                (sorted(ends.map(|v| numbers[v])), position(point, level))
            })
            .collect();
        mesh.bend_edges(&middles);
        mesh.with_domains(domain_names.0, &domains)
            .with_interfaces()
    }
}

#[cfg(test)]
mod tests {
    use std::f64::consts::PI;

    use weakform_geometry::Sketch;

    use super::*;
    use crate::{MeshOptions, mesh_sketch};

    fn volume(mesh: &Mesh, domain: &str) -> f64 {
        let domain = mesh.domain(domain).unwrap();
        let cells = (0..mesh.cell_count()).filter(|&c| mesh.cell_domain(c) == domain);
        cells.map(|c| mesh.cell_measure(c)).sum()
    }

    fn area(mesh: &Mesh, boundary: &str) -> f64 {
        mesh.boundary_measure(mesh.boundary(boundary).unwrap())
    }

    /// A disc inside of a plate.
    fn plate() -> Mesh {
        let mut sketch = Sketch::default();
        let outer = sketch.polygon(
            &[[0.0, 0.0], [3.0, 0.0], [3.0, 2.0], [0.0, 2.0]],
            &["front", "side", "back", "side"],
        );
        let rim = sketch.circle("rim", [1.0, 1.0], 0.5);
        sketch.domain("plate", &[&outer, &[rim]]);
        sketch.domain("disc", &[&[rim]]);
        mesh_sketch(&sketch, &MeshOptions::with_size(0.3)).unwrap()
    }

    #[test]
    fn layers_have_the_right_volumes() {
        let layer = |name: &str, thickness, domains: [Option<&str>; 2]| Layer {
            name: Some(name.to_owned()),
            thickness,
            divisions: 2,
            domains: domains.map(|d| d.map(str::to_owned)).to_vec(),
        };
        let mesh = extrude(
            &plate(),
            &[
                layer("base", 0.5, [Some("copper"), Some("copper")]),
                layer("middle", 0.2, [Some("resin"), Some("pin")]),
                layer("end", 0.3, [None, Some("pin")]),
            ],
        );
        let disc = PI * 0.25;
        for (name, expected) in [
            ("copper", 3.0),
            ("resin", 0.2 * (6.0 - disc)),
            ("pin", 0.5 * disc),
        ] {
            let value = volume(&mesh, name);
            assert!((value / expected - 1.0).abs() < 1e-3, "{name}: {value}");
        }
        for (name, expected) in [
            ("base_bottom", 6.0),
            ("base_side", 2.0),
            ("middle_top", 6.0 - disc),
            ("middle_front", 0.6),
            ("middle_rim", 0.2 * PI),
            ("end_rim", 0.3 * PI),
            ("end_top", disc),
            ("copper/resin", 6.0 - disc),
            ("copper/pin", disc),
        ] {
            let value = area(&mesh, name);
            assert!((value / expected - 1.0).abs() < 1e-3, "{name}: {value}");
        }
        assert!(mesh.boundary("base_top").is_none());
    }

    #[test]
    fn turned_solids_are_round() {
        // Half a disc that touches the axis, with a ring around it.
        let mut sketch = Sketch::default();
        let points = [(0.0, -1.0), (0.0, 1.0), (2.0, 1.0), (2.0, -1.0)];
        let [a, b, c, d] = points.map(|(x, y)| sketch.point(x, y));
        let axis = sketch.line("axis", b, a);
        let arc = sketch.arc("ball", [0.0; 2], a, b);
        let outside: Vec<usize> = [(a, d), (d, c), (c, b)]
            .iter()
            .map(|&(p, q)| sketch.line("outside", p, q))
            .collect();
        sketch.domain("inner", &[&[arc, axis]]);
        sketch.domain("outer", &[&[outside[0], outside[1], outside[2], arc]]);
        let base = mesh_sketch(&sketch, &MeshOptions::with_size(0.4)).unwrap();
        for (angle, divisions) in [(2.0 * PI, 12), (PI / 2.0, 3)] {
            let mesh = revolve(&base, angle, divisions);
            let part = angle / (2.0 * PI);
            let ball = volume(&mesh, "inner") / (part * 4.0 / 3.0 * PI);
            let total = volume(&mesh, "outer") + volume(&mesh, "inner");
            let surface = area(&mesh, "ball") / (part * 4.0 * PI);
            println!("{ball} {total} {surface}");
            assert!((ball - 1.0).abs() < 3e-3, "{ball}");
            assert!((total / (part * 8.0 * PI) - 1.0).abs() < 1e-3, "{total}");
            assert!((surface - 1.0).abs() < 2e-3, "{surface}");
            assert!(mesh.boundary("axis").is_none());
            let has_ends = mesh.boundary("start").is_some() && mesh.boundary("end").is_some();
            assert_eq!(has_ends, part < 1.0);
            if has_ends {
                assert!((area(&mesh, "start") / 4.0 - 1.0).abs() < 1e-9);
            }
        }
    }
}
