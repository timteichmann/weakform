use crate::vector::{Point, add, distance, norm, scale, sub};
use crate::{Curve, Edge, EdgeUse, Face, Frame, Solid, Surface};

/// A drawing in the xy plane that divides a region into named domains.
///
/// Domains that touch must share the edges between them. Edges carry the names
/// of boundaries and interfaces; several edges may have the same name.
#[derive(Clone, Debug, Default)]
pub struct Sketch {
    geometry: Solid,
    edge_names: Vec<String>,
    repeated: Vec<([usize; 2], bool)>,
}

impl Sketch {
    /// Adds a point and returns its index.
    pub fn point(&mut self, x: f64, y: f64) -> usize {
        self.geometry.vertices.push([x, y, 0.0]);
        self.geometry.vertices.len() - 1
    }

    /// Adds any curve in the plane between two points and returns the index of the edge.
    pub fn curve(&mut self, name: &str, curve: Curve, vertices: [usize; 2]) -> usize {
        self.geometry.edges.push(Edge {
            curve,
            vertices,
            mesh_size: None,
        });
        self.edge_names.push(name.to_owned());
        self.edge_names.len() - 1
    }

    /// Connects two points by a straight line and returns the index of the edge.
    pub fn line(&mut self, name: &str, start: usize, end: usize) -> usize {
        let [a, b] = [start, end].map(|v| self.geometry.vertices[v]);
        self.curve(name, Curve::Line { start: a, end: b }, [start, end])
    }

    /// Connects two points counterclockwise around a center.
    ///
    /// # Panics
    /// If the points have different distances from the center.
    pub fn arc(&mut self, name: &str, center: [f64; 2], start: usize, end: usize) -> usize {
        let center: Point = [center[0], center[1], 0.0];
        let [a, b] = [start, end].map(|v| sub(self.geometry.vertices[v], center));
        let radius = norm(a);
        assert!(
            (norm(b) - radius).abs() < 1e-9 * radius,
            "arc points not on common circle"
        );
        let [from, to] = [a, b].map(|p| p[1].atan2(p[0]));
        let sweep = (to - from).rem_euclid(std::f64::consts::TAU);
        let curve = Curve::Arc {
            center,
            x: [radius, 0.0, 0.0],
            y: [0.0, radius, 0.0],
            start_angle: from,
            sweep: if start == end {
                std::f64::consts::TAU
            } else {
                sweep
            },
        };
        self.curve(name, curve, [start, end])
    }

    /// Adds a full circle and returns the index of its only edge.
    pub fn circle(&mut self, name: &str, center: [f64; 2], radius: f64) -> usize {
        let start = self.point(center[0] + radius, center[1]);
        self.arc(name, center, start, start)
    }

    /// Adds a closed polygon and returns its edges. Side `i` starts at point `i`.
    pub fn polygon(&mut self, points: &[[f64; 2]], names: &[&str]) -> Vec<usize> {
        assert_eq!(points.len(), names.len());
        let indices: Vec<usize> = points.iter().map(|&[x, y]| self.point(x, y)).collect();
        (0..points.len())
            .map(|i| self.line(names[i], indices[i], indices[(i + 1) % points.len()]))
            .collect()
    }

    /// Asks for smaller mesh edges along an edge.
    pub fn refine(&mut self, edge: usize, mesh_size: f64) {
        self.geometry.edges[edge].mesh_size = Some(mesh_size);
    }

    /// Asks for the same division of edges and others that are their moved copies.
    ///
    /// Returns whether every edge has a copy.
    pub fn repeat(&mut self, first: &[usize], second: &[usize]) -> bool {
        let edges = &self.geometry.edges;
        let middle = |list: &[usize]| {
            let points = list.iter().map(|&edge| edges[edge].curve.point(0.5));
            scale(points.fold([0.0; 3], add), 1.0 / list.len().max(1) as f64)
        };
        let shift = sub(middle(second), middle(first));
        self.repeat_moved(first, second, |point| add(point, shift))
    }

    /// Like [`Sketch::repeat`] for copies that are turned around a center.
    pub fn repeat_turned(&mut self, first: &[usize], second: &[usize], center: Point) -> bool {
        let edges = &self.geometry.edges;
        // The angle of the point that is farthest away.
        let angle = |list: &[usize]| {
            let ends = list.iter().flat_map(|&edge| [0.0, 1.0].map(|t| (edge, t)));
            let ways = ends.map(|(edge, t)| sub(edges[edge].curve.point(t), center));
            let distance = |way: &Point| way[0].hypot(way[1]);
            let farthest = ways.max_by(|a, b| distance(a).total_cmp(&distance(b)));
            farthest.map_or(0.0, |way| way[1].atan2(way[0]))
        };
        let (sin, cos) = (angle(second) - angle(first)).sin_cos();
        self.repeat_moved(first, second, |point| {
            let [x, y, _] = sub(point, center);
            add(center, [cos * x - sin * y, sin * x + cos * y, 0.0])
        })
    }

    fn repeat_moved(
        &mut self,
        first: &[usize],
        second: &[usize],
        movement: impl Fn(Point) -> Point,
    ) -> bool {
        let edges = &self.geometry.edges;
        let tolerance = 1e-6 * self.geometry.diagonal();
        let is_copy = |edge: usize, other: usize, opposite: bool| {
            (0..=4).map(|i| f64::from(i) / 4.0).all(|t| {
                let point = movement(edges[edge].curve.point(t));
                let copy = edges[other].curve.point(if opposite { 1.0 - t } else { t });
                distance(point, copy) < tolerance
            })
        };
        let mut pairs = Vec::with_capacity(first.len());
        for &edge in first {
            let mut candidates = second.iter().flat_map(|&e| [(e, false), (e, true)]);
            if let Some((copy, opposite)) = candidates.find(|&(e, o)| is_copy(edge, e, o)) {
                pairs.push(([edge, copy], opposite));
            }
        }
        self.repeated.extend(&pairs);
        first.len() == second.len() && pairs.len() == first.len()
    }

    /// Pairs of edges with the same division, and whether their directions are
    /// opposite.
    pub fn repeated(&self) -> &[([usize; 2], bool)] {
        &self.repeated
    }

    /// Adds a domain enclosed by loops of consecutive edges in any direction.
    ///
    /// All loops but one describe holes.
    ///
    /// # Panics
    /// If the edges of a loop are not connected.
    pub fn domain(&mut self, name: &str, loops: &[&[usize]]) {
        let loops = loops.iter().map(|edges| self.orient(edges)).collect();
        self.geometry.faces.push(Face {
            name: name.to_owned(),
            surface: Surface::Plane(Frame::identity()),
            loops,
            mesh_size: None,
        });
    }

    fn orient(&self, edges: &[usize]) -> Vec<EdgeUse> {
        let ends = |edge: usize| self.geometry.edges[edge].vertices;
        [false, true]
            .into_iter()
            .find_map(|first_reversed| {
                let start = ends(edges[0])[usize::from(first_reversed)];
                let mut position = start;
                let mut path = Vec::with_capacity(edges.len());
                for (index, &edge) in edges.iter().enumerate() {
                    let [a, b] = ends(edge);
                    let reversed = if index == 0 {
                        first_reversed
                    } else {
                        a != position
                    };
                    let (from, to) = if reversed { (b, a) } else { (a, b) };
                    if from != position {
                        return None;
                    }
                    position = to;
                    path.push(EdgeUse { edge, reversed });
                }
                (position == start).then_some(path)
            })
            .expect("loop edges not connected in given order")
    }

    /// The domains as faces, with their edges and vertices.
    pub fn geometry(&self) -> &Solid {
        &self.geometry
    }

    /// The name of each edge.
    pub fn edge_names(&self) -> &[String] {
        &self.edge_names
    }
}
