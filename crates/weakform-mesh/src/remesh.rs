//! New meshes for a given metric.
//!
//! All changes are of one kind. The cells that contain some vertices, such as the ends of
//! an edge, are replaced by cells that connect a point with the sides of this cavity. With
//! a new point, this divides an edge. With one that exists, it removes a vertex or connects
//! others. Sides on boundaries, and edges between these, change by the same rule.
//!
//! Edges shall have a length of 1 in a metric. Metrics are interpolated by their logarithms.

use std::collections::HashMap;

use weakform_geometry::vector::{Point, add, cross, dot, norm, scale, sub};

use crate::contour::{Contour, Key, key};
use crate::locate::Locator;
use crate::metric::{Metric, edge_length};
use crate::{
    BoundaryFacet, BoundaryId, EDGE_VERTICES, Mesh, NONE, edge_count, facet_vertices, signed_volume,
};

/// Edges are divided beyond this length and removed below its inverse.
const LONGEST: f64 = std::f64::consts::SQRT_2;
/// Divisions do not create shorter edges.
const SHORTEST: f64 = 0.55;
const MAX_ROUNDS: usize = 12;
/// Rounds that only improve the shape of cells.
const FINAL_ROUNDS: usize = 5;
/// Cells of a better quality are left alone.
const GOOD: f64 = 0.7;
/// Changes of the lengths of edges do not make cells worse than this.
const POOR: f64 = 0.2;
/// The cosine of the largest angle between old and new sides on curved surfaces.
const TURN: f64 = 0.8;
/// The same for surfaces that are given by flat cells, which keep their shape.
const FLAT_TURN: f64 = 1.0 - 1e-9;
/// The length of cells on round surfaces, relative to the radius.
const ROUND: f64 = 0.4;
/// The largest part of the thickness of cells on round surfaces that these bend by.
const BEND: f64 = 0.25;

/// Where a vertex may move.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Place {
    Inside,
    Face(usize),
    Curve(usize),
    Corner,
}

struct Remesher<'a> {
    dimension: usize,
    is_curved: bool,
    /// The cosine of the largest angle between old and new facets.
    turn: f64,
    contour: Contour,
    background: Locator<'a>,
    /// Logarithms of the metric at the vertices of the background.
    logarithms: Vec<Metric>,
    points: Vec<Point>,
    metrics: Vec<Metric>,
    places: Vec<Place>,
    /// Cells of the background that contain the vertices.
    homes: Vec<usize>,
    /// Removed cells start with [`NONE`].
    cells: Vec<[usize; 4]>,
    domains: Vec<usize>,
    qualities: Vec<f64>,
    free: Vec<usize>,
    incident: Vec<Vec<usize>>,
    facets: HashMap<Key, usize>,
    curves: HashMap<Key, usize>,
    /// Counts the attempts to improve something.
    clock: usize,
    /// When the cells around each vertex changed last.
    changed: Vec<usize>,
    /// When reconnecting each cell and moving each vertex were tried last.
    tried: Vec<usize>,
    moved: Vec<usize>,
}

/// The replacement of a cavity.
struct Change {
    old: Vec<usize>,
    new: Vec<([usize; 4], usize)>,
    old_facets: Vec<(Key, usize)>,
    new_facets: Vec<(Key, usize)>,
    old_curves: Vec<(Key, usize)>,
    new_curves: Vec<(Key, usize)>,
}

/// Limits the growth of sizes along the edges of a mesh to a rate.
fn grade_metrics(mesh: &Mesh, metrics: &mut [Metric], rate: f64) {
    const SWEEPS: usize = 30;
    let mut is_active = vec![true; metrics.len()];
    for _ in 0..SWEEPS {
        let mut changed = vec![false; metrics.len()];
        for &[a, b] in mesh.edges() {
            let way = sub(mesh.vertices()[b], mesh.vertices()[a]);
            for (from, to) in [(a, b), (b, a)] {
                if !is_active[from] && !changed[from] {
                    continue;
                }
                let limited = metrics[to].intersect(&metrics[from].grown(way, rate));
                if limited.determinant() > 1.02 * metrics[to].determinant() && limited.is_valid() {
                    metrics[to] = limited;
                    changed[to] = true;
                }
            }
        }
        if !changed.contains(&true) {
            return;
        }
        is_active = changed;
    }
}

/// The number of cells that a mesh for the metric has, approximately.
pub fn count_cells(mesh: &Mesh, metrics: &[Metric]) -> f64 {
    let unit = regular_measure(mesh.dimension());
    let cells = (0..mesh.cell_count()).map(|cell| {
        let vertices = mesh.cell_vertices(cell);
        let densities = vertices.iter().map(|&v| metrics[v].determinant().sqrt());
        densities.sum::<f64>() / vertices.len() as f64 * mesh.cell_measure(cell)
    });
    // Tetrahedra of the best shape do not fill the space.
    let filling = if mesh.dimension() == 3 { 1.3 } else { 1.05 };
    filling * cells.sum::<f64>() / unit
}

/// The size of a regular cell with edges of length 1.
fn regular_measure(dimension: usize) -> f64 {
    if dimension == 3 {
        std::f64::consts::SQRT_2 / 12.0
    } else {
        f64::sqrt(3.0) / 4.0
    }
}

impl Mesh {
    /// Whether [`Mesh::remeshed`] is available. It is not for surfaces in space and for
    /// meshes that repeat themselves.
    pub fn can_be_remeshed(&self) -> bool {
        self.dimension > 1 && !self.is_surface() && self.repetition_is_empty()
    }

    /// Reduces sizes, given at the vertices, so that round surfaces are resolved and that
    /// sizes grow with a limited rate.
    pub fn limit_metrics(&self, metrics: &mut [Metric], rate: f64) {
        for (&vertex, &(curvature, normal)) in &Contour::new(self).curvatures {
            let thickness = 1.0 / metrics[vertex].length(normal);
            let limit = (ROUND / curvature).min((8.0 * BEND * thickness / curvature).sqrt());
            let value = limit.powi(-2);
            let across = -value * (1.0 - 1e-6);
            let dyad = Metric::from_eigen([(across, normal), (0.0, normal), (0.0, normal)]);
            let around = Metric::combine([
                (1.0, Metric([value, value, value, 0.0, 0.0, 0.0])),
                (1.0, dyad),
            ]);
            let mut limited = metrics[vertex].intersect(&around);
            if self.dimension == 2 {
                limited.0[2] = 1.0;
            }
            if limited.is_valid() {
                metrics[vertex] = limited;
            }
        }
        grade_metrics(self, metrics, rate);
    }

    /// A mesh of the same shape whose edges have a length of about 1 in a metric, which is
    /// given at the vertices of this one.
    ///
    /// Boundaries, domains and their names remain. Curved surfaces keep their shape as far
    /// as it is known from this mesh. See [`Mesh::limit_metrics`] for sizes that suit them.
    ///
    /// # Panics
    /// If [`Mesh::can_be_remeshed`] is false or the metric is not valid.
    pub fn remeshed(&self, metrics: &[Metric]) -> Mesh {
        let turn = if self.is_curved() { TURN } else { FLAT_TURN };
        self.remeshed_with(metrics, turn)
    }

    /// Like [`Mesh::remeshed`] with the cosine of the largest angle between old and new facets.
    pub(crate) fn remeshed_with(&self, metrics: &[Metric], turn: f64) -> Mesh {
        assert!(self.can_be_remeshed());
        assert_eq!(metrics.len(), self.vertices.len());
        assert!(metrics.iter().all(Metric::is_valid));
        // Without a name, sides between domains have to remain as well.
        let mut tagged = self.clone();
        tagged.tag_interfaces();
        let contour = Contour::new(&tagged);
        let mut remesher = Remesher::new(self, &tagged, contour, metrics, turn);
        remesher.qualities = remesher
            .cells
            .iter()
            .map(|cell| remesher.quality(cell))
            .collect();
        remesher.run();
        remesher.finish(self)
    }

    /// Adds boundaries for all sides between domains that have none.
    fn tag_interfaces(&mut self) {
        let mut taken = vec![[false; 4]; self.cells.len()];
        for facet in &self.boundary_facets {
            for (cell, side) in self.facet_sides(facet) {
                taken[cell][side] = true;
            }
        }
        let mut pairs = HashMap::new();
        for cell in 0..self.cells.len() {
            for facet in 0..=self.dimension {
                let Some(other) = self.neighbor(cell, facet) else {
                    continue;
                };
                let pair = [self.domains[cell].0, self.domains[other].0];
                if taken[cell][facet] || pair[0] >= pair[1] {
                    continue;
                }
                let next = self.boundary_names.len();
                let boundary = *pairs.entry(pair).or_insert_with(|| {
                    self.boundary_names.push(String::new());
                    next
                });
                self.boundary_facets.push(BoundaryFacet {
                    cell,
                    facet,
                    boundary: BoundaryId(boundary),
                });
            }
        }
    }
}

/// Smaller improvements of a quality are not worth a change.
fn least_gain(quality: f64) -> f64 {
    (0.1 * quality).clamp(1e-4, 0.01)
}

impl<'a> Remesher<'a> {
    fn new(
        background: &'a Mesh,
        tagged: &Mesh,
        contour: Contour,
        metrics: &[Metric],
        turn: f64,
    ) -> Self {
        let dimension = tagged.dimension;
        let count = tagged.vertices.len();
        let mut places = vec![Place::Inside; count];
        for (facet, &group) in &contour.facets {
            for &v in &facet[..dimension] {
                places[v] = Place::Face(group);
            }
        }
        for (edge, &curve) in &contour.edges {
            for &v in &edge[..2] {
                places[v] = Place::Curve(curve);
            }
        }
        for &v in &contour.corners {
            places[v] = Place::Corner;
        }
        let mut incident = vec![Vec::new(); count];
        let mut homes = vec![0; count];
        for (index, cell) in tagged.cells.iter().enumerate() {
            for &v in &cell[..=dimension] {
                incident[v].push(index);
                homes[v] = index;
            }
        }
        Remesher {
            dimension,
            is_curved: tagged.is_curved(),
            turn,
            background: Locator::new(background),
            logarithms: metrics.iter().map(|metric| metric.map(f64::ln)).collect(),
            points: tagged.vertices.clone(),
            metrics: metrics.to_vec(),
            places,
            homes,
            cells: tagged.cells.clone(),
            domains: tagged.domains.iter().map(|domain| domain.0).collect(),
            qualities: Vec::new(),
            free: Vec::new(),
            incident,
            facets: contour.facets.clone(),
            curves: contour.edges.clone(),
            clock: 1,
            changed: vec![1; count],
            tried: vec![0; tagged.cells.len()],
            moved: vec![0; count],
            contour,
        }
    }

    fn run(&mut self) {
        for _ in 0..MAX_ROUNDS {
            let divided = self.divide_long_edges();
            let removed = self.remove_short_edges();
            self.reconnect();
            self.smooth();
            let count = self.cells.len() - self.free.len();
            if 100 * (divided + removed) <= count {
                break;
            }
        }
        for _ in 0..FINAL_ROUNDS {
            if self.reconnect() + self.smooth() == 0 {
                break;
            }
        }
    }

    fn finish(self, original: &Mesh) -> Mesh {
        let mut numbers = vec![NONE; self.points.len()];
        let mut vertices = Vec::new();
        for (v, &point) in self.points.iter().enumerate() {
            if !self.incident[v].is_empty() {
                numbers[v] = vertices.len();
                vertices.push(point);
            }
        }
        let alive = (0..self.cells.len()).filter(|&c| self.cells[c][0] != NONE);
        let alive: Vec<usize> = alive.collect();
        let renumber = |v: usize| if v == NONE { NONE } else { numbers[v] };
        let cells = alive.iter().map(|&c| self.cells[c].map(renumber));
        let named = original.boundary_names.len();
        let facets: HashMap<Key, usize> = self
            .facets
            .iter()
            .map(|(facet, &group)| (key(&facet.map(renumber)), self.contour.boundaries[group]))
            .filter(|(_, boundary)| *boundary < named)
            .collect();
        let classify = |facet: &[usize]| facets.get(&key(facet)).copied();
        let names = original.boundary_names.clone();
        let domains: Vec<usize> = alive.iter().map(|&c| self.domains[c]).collect();
        let mesh = if self.dimension == 3 {
            Mesh::new(vertices, cells.collect(), names, classify)
        } else {
            let cells = cells.map(|[a, b, c, _]| [a, b, c]).collect();
            Mesh::new(vertices, cells, names, classify)
        };
        let mut mesh = mesh.with_domains(original.domain_names.clone(), &domains);
        if !self.is_curved {
            return mesh;
        }
        let mut middles = HashMap::new();
        for (facet, &group) in &self.facets {
            let ends = &facet[..self.dimension];
            for i in 0..ends.len() {
                for j in 0..i {
                    let (a, b) = (ends[i], ends[j]);
                    let edge = [numbers[a].min(numbers[b]), numbers[a].max(numbers[b])];
                    middles.entry(edge).or_insert_with(|| {
                        let middle = scale(add(self.points[a], self.points[b]), 0.5);
                        match self.curves.get(&key(&[a, b])) {
                            Some(&curve) => self.contour.on_curve(curve, middle),
                            None => self.contour.on_face(group, middle),
                        }
                    });
                }
            }
        }
        mesh.bend_edges(&middles);
        mesh
    }

    /// The metric at a point, and the cell of the background that contains it.
    fn metric_at(&self, point: Point, start: usize) -> (Metric, usize) {
        let found = self.background.find(point, start, |_| true);
        let (cell, coordinates) = found.expect("the background has cells");
        let inside = coordinates.map(|l| l.max(0.0));
        let sum: f64 = inside.iter().sum();
        let vertices = self.cells_of_background(cell);
        let parts = vertices.iter().zip(inside);
        let logarithm = Metric::combine(parts.map(|(&v, l)| (l / sum, self.logarithms[v])));
        (logarithm.map(f64::exp), cell)
    }

    fn cells_of_background(&self, cell: usize) -> &[usize] {
        self.background.mesh().cell_vertices(cell)
    }

    fn vertices<'b>(&self, cell: &'b [usize; 4]) -> &'b [usize] {
        &cell[..=self.dimension]
    }

    /// The size of a cell, which is negative if it is inverted.
    fn measure(&self, cell: &[usize; 4]) -> f64 {
        if self.dimension == 3 {
            return signed_volume(cell.map(|v| self.points[v]));
        }
        let [a, b, c] = [0, 1, 2].map(|i| self.points[cell[i]]);
        let (u, v) = (sub(b, a), sub(c, a));
        (u[0] * v[1] - u[1] * v[0]) / 2.0
    }

    /// 1 for a cell that is regular in the metric, and 0 for a flat one.
    fn quality(&self, cell: &[usize; 4]) -> f64 {
        let measure = self.measure(cell);
        if measure <= 0.0 {
            return -1.0;
        }
        let vertices = self.vertices(cell);
        let share = 1.0 / vertices.len() as f64;
        let metric = Metric::combine(vertices.iter().map(|&v| (share, self.metrics[v])));
        let edges = EDGE_VERTICES.iter().take(edge_count(self.dimension));
        let squares: f64 = edges
            .map(|&[a, b]| {
                let edge = sub(self.points[cell[a]], self.points[cell[b]]);
                dot(edge, metric.apply(edge))
            })
            .sum();
        let mean = squares / edge_count(self.dimension) as f64;
        let size = measure * metric.determinant().max(0.0).sqrt();
        size / regular_measure(self.dimension) / mean.powf(self.dimension as f64 / 2.0)
    }

    fn worst(&self, cells: impl IntoIterator<Item = usize>) -> f64 {
        let qualities = cells.into_iter().map(|c| self.qualities[c]);
        qualities.fold(f64::INFINITY, f64::min)
    }

    fn length(&self, a: usize, b: usize) -> f64 {
        let edge = sub(self.points[b], self.points[a]);
        edge_length(edge, &self.metrics[a], &self.metrics[b])
    }

    fn cells_with(&self, vertices: &[usize]) -> Vec<usize> {
        let first = self.incident[vertices[0]].iter().copied();
        first
            .filter(|&c| vertices[1..].iter().all(|v| self.cells[c].contains(v)))
            .collect()
    }

    /// All edges with their lengths.
    fn edges(&self) -> Vec<([usize; 2], f64)> {
        let mut edges = Vec::new();
        for cell in self.cells.iter().filter(|cell| cell[0] != NONE) {
            for [a, b] in EDGE_VERTICES.iter().take(edge_count(self.dimension)) {
                let (a, b) = (cell[*a], cell[*b]);
                edges.push([a.min(b), a.max(b)]);
            }
        }
        edges.sort_unstable();
        edges.dedup();
        let lengths = edges.into_iter().map(|[a, b]| ([a, b], self.length(a, b)));
        lengths.collect()
    }

    /// Connects a point with the sides of the cavity of some vertices.
    ///
    /// Returns `None` if boundaries would touch themselves.
    fn change(&self, selected: &[usize], point: usize) -> Option<Change> {
        let old = self.cells_with(selected);
        let mut change = Change {
            new: Vec::with_capacity(2 * old.len()),
            old,
            old_facets: Vec::new(),
            new_facets: Vec::new(),
            old_curves: Vec::new(),
            new_curves: Vec::new(),
        };
        let with_point = |mut simplex: [usize; 4], from: usize| {
            for v in &mut simplex {
                if *v == from {
                    *v = point;
                }
            }
            simplex
        };
        let is_outer = selected.iter().all(|&v| self.places[v] != Place::Inside);
        for &index in &change.old {
            let cell = self.cells[index];
            if !cell.contains(&point) {
                let parts = selected.iter().map(|&v| with_point(cell, v));
                change
                    .new
                    .extend(parts.map(|cell| (cell, self.domains[index])));
            }
            if !is_outer {
                continue;
            }
            for facet in 0..=self.dimension {
                let vertices = facet_vertices(self.dimension, facet);
                let mut own = [NONE; 3];
                for (own, &v) in own.iter_mut().zip(vertices) {
                    *own = cell[v];
                }
                if !selected.iter().all(|v| own.contains(v)) {
                    continue;
                }
                own.sort_unstable();
                if let Some(&group) = self.facets.get(&own) {
                    if !change.old_facets.contains(&(own, group)) {
                        change.old_facets.push((own, group));
                    }
                }
            }
            if self.dimension < 3 || self.curves.is_empty() {
                continue;
            }
            for [a, b] in EDGE_VERTICES {
                let edge = key(&[cell[a], cell[b]]);
                if !selected.iter().all(|v| edge.contains(v)) {
                    continue;
                }
                if let Some(&curve) = self.curves.get(&edge) {
                    if !change.old_curves.contains(&(edge, curve)) {
                        change.old_curves.push((edge, curve));
                    }
                }
            }
        }
        let replace = |old: &[(Key, usize)], known: &HashMap<Key, usize>| {
            let mut new: Vec<(Key, usize)> = Vec::new();
            for &(part, group) in old.iter().filter(|(part, _)| !part.contains(&point)) {
                for &v in selected {
                    let mut next = part;
                    for entry in &mut next {
                        if *entry == v {
                            *entry = point;
                        }
                    }
                    next.sort_unstable();
                    let is_known = known.contains_key(&next);
                    if is_known || new.iter().any(|(other, _)| *other == next) {
                        return None;
                    }
                    new.push((next, group));
                }
            }
            Some(new)
        };
        change.new_facets = replace(&change.old_facets, &self.facets)?;
        change.new_curves = replace(&change.old_curves, &self.curves)?;
        Some(change)
    }

    /// The direction across a side.
    fn normal(&self, facet: &Key) -> Point {
        let [a, b] = [facet[0], facet[1]].map(|v| self.points[v]);
        let normal = if self.dimension == 3 {
            cross(sub(b, a), sub(self.points[facet[2]], a))
        } else {
            [b[1] - a[1], a[0] - b[0], 0.0]
        };
        scale(normal, 1.0 / norm(normal).max(f64::MIN_POSITIVE))
    }

    /// Whether boundaries keep their shape.
    fn keeps_shape(&self, change: &Change) -> bool {
        if change.old_facets.is_empty() {
            return true;
        }
        let limit = self.turn;
        let normals = |facets: &[(Key, usize)]| -> Vec<(Point, usize)> {
            let parts = facets.iter();
            parts.map(|(f, group)| (self.normal(f), *group)).collect()
        };
        let (old, new) = (normals(&change.old_facets), normals(&change.new_facets));
        let covers = |all: &[(Point, usize)], others: &[(Point, usize)]| {
            all.iter().all(|(normal, group)| {
                let mut same = others.iter().filter(|(_, other)| other == group);
                same.any(|(other, _)| dot(*normal, *other).abs() >= limit)
            })
        };
        covers(&new, &old) && covers(&old, &new)
    }

    fn apply(&mut self, change: Change) {
        for &index in &change.old {
            let cell = std::mem::replace(&mut self.cells[index], [NONE; 4]);
            for v in &cell[..=self.dimension] {
                self.incident[*v].retain(|&other| other != index);
                self.changed[*v] = self.clock;
            }
            self.free.push(index);
        }
        for (cell, domain) in change.new {
            let index = self.free.pop().unwrap_or(self.cells.len());
            let quality = self.quality(&cell);
            if index == self.cells.len() {
                self.qualities.push(quality);
                self.cells.push(cell);
                self.domains.push(domain);
                self.tried.push(0);
            } else {
                self.qualities[index] = quality;
                self.cells[index] = cell;
                self.tried[index] = 0;
                self.domains[index] = domain;
            }
            for v in &cell[..=self.dimension] {
                self.incident[*v].push(index);
                self.changed[*v] = self.clock;
            }
        }
        for (facet, _) in &change.old_facets {
            self.facets.remove(facet);
        }
        self.facets.extend(change.new_facets);
        for (edge, _) in &change.old_curves {
            self.curves.remove(edge);
        }
        self.curves.extend(change.new_curves);
    }

    /// The lowest quality of the new cells, or `None` if it is not above a limit.
    fn new_quality(&self, change: &Change, limit: f64) -> Option<f64> {
        let mut worst = f64::INFINITY;
        for (cell, _) in &change.new {
            worst = worst.min(self.quality(cell));
            if worst <= limit {
                return None;
            }
        }
        Some(worst)
    }

    fn divide_long_edges(&mut self) -> usize {
        const PASSES: usize = 6;
        let mut total = 0;
        for _ in 0..PASSES {
            let mut edges = self.edges();
            edges.retain(|(_, length)| *length > LONGEST);
            edges.sort_by(|a, b| b.1.total_cmp(&a.1));
            let mut count = 0;
            for (edge, _) in &edges {
                count += usize::from(self.divide_edge(*edge));
            }
            total += count;
            if 50 * count < edges.len() || count == 0 {
                break;
            }
        }
        total
    }

    fn divide_edge(&mut self, [a, b]: [usize; 2]) -> bool {
        // The edge may be gone.
        let around = self.cells_with(&[a, b]);
        if around.is_empty() {
            return false;
        }
        let ends = key(&[a, b]);
        let mut place = Place::Inside;
        if let Some(&curve) = self.curves.get(&ends) {
            place = Place::Curve(curve);
        } else if self.places[a] != Place::Inside && self.places[b] != Place::Inside {
            let mut groups = around.iter().flat_map(|&c| self.cells[c]).filter_map(|v| {
                let is_beside = self.dimension == 3 && ![a, b, NONE].contains(&v);
                let side = if is_beside { key(&[a, b, v]) } else { ends };
                self.facets.get(&side)
            });
            if let Some(&group) = groups.next() {
                place = Place::Face(group);
            }
        }
        // The middle in the metric, where sizes change exponentially.
        let edge = sub(self.points[b], self.points[a]);
        let ratio = self.metrics[a].length(edge) / self.metrics[b].length(edge);
        let along = if (ratio - 1.0).abs() < 0.01 {
            0.5
        } else {
            // The length up to t is (1 - r^-t), with the ratio r of the lengths.
            -((1.0 + 1.0 / ratio) / 2.0).ln() / ratio.ln()
        };
        let along = along.clamp(0.25, 0.75);
        let chord = add(self.points[a], scale(edge, along));
        let target = match place {
            Place::Face(face) => self.contour.on_face(face, chord),
            Place::Curve(curve) => self.contour.on_curve(curve, chord),
            _ => chord,
        };
        let (metric, home) = self.metric_at(target, self.homes[a]);
        let new = self.points.len();
        self.points.push(target);
        self.metrics.push(metric);
        self.places.push(place);
        self.homes.push(home);
        self.incident.push(Vec::new());
        self.changed.push(self.clock);
        self.moved.push(0);
        if let Some(change) = self.change(&[a, b], new) {
            let limit = POOR.min(0.7 * self.worst(change.old.iter().copied()));
            let mut others = around.iter().flat_map(|&c| self.cells[c]);
            let is_far = others.all(|v| v == NONE || self.length(v, new) >= SHORTEST);
            if is_far && self.new_quality(&change, limit).is_some() && self.keeps_shape(&change) {
                self.apply(change);
                return true;
            }
        }
        self.points.pop();
        self.metrics.pop();
        self.places.pop();
        self.homes.pop();
        self.incident.pop();
        self.changed.pop();
        self.moved.pop();
        false
    }

    fn remove_short_edges(&mut self) -> usize {
        let mut edges = self.edges();
        edges.retain(|(_, length)| *length < 1.0 / LONGEST);
        edges.sort_by(|a, b| a.1.total_cmp(&b.1));
        let mut count = 0;
        for ([a, b], _) in edges {
            if self.incident[a].is_empty() || self.incident[b].is_empty() {
                continue;
            }
            count += usize::from(self.remove_vertex(a, b) || self.remove_vertex(b, a));
        }
        count
    }

    /// Moves a vertex to one next to it, which removes the cells between them.
    fn remove_vertex(&mut self, vertex: usize, target: usize) -> bool {
        let place = self.places[vertex];
        match place {
            Place::Corner => return false,
            Place::Curve(_) if self.curves.get(&key(&[vertex, target])).is_none() => return false,
            Place::Face(_) if self.places[target] == Place::Inside => return false,
            _ => {}
        }
        let Some(change) = self.change(&[vertex], target) else {
            return false;
        };
        // Both must have been connected, and along the same surface.
        if change.new.is_empty() || change.new.len() == change.old.len() {
            return false;
        }
        if let Place::Face(_) = place {
            let mut facets = change.old_facets.iter();
            if !facets.any(|(facet, _)| facet.contains(&target)) {
                return false;
            }
        }
        let mut longest: f64 = LONGEST;
        for &c in &change.old {
            for &v in self.vertices(&self.cells[c]) {
                if v != vertex {
                    longest = longest.max(self.length(vertex, v));
                }
            }
        }
        let is_near = change.new.iter().all(|(cell, _)| {
            let mut vertices = self.vertices(cell).iter();
            vertices.all(|&v| v == target || self.length(target, v) <= longest)
        });
        if !is_near {
            return false;
        }
        let limit = POOR.min(self.worst(change.old.iter().copied()));
        if self.new_quality(&change, limit).is_none() || !self.keeps_shape(&change) {
            return false;
        }
        self.apply(change);
        true
    }

    /// Improves cells by connecting vertices differently.
    fn reconnect(&mut self) -> usize {
        let mut count = 0;
        for index in 0..self.cells.len() {
            let cell = self.cells[index];
            // Without changes nearby, another attempt would fail again.
            let is_due = cell[0] != NONE && {
                let mut own = self.vertices(&cell).iter();
                own.any(|&v| self.changed[v] > self.tried[index])
            };
            if is_due && self.qualities[index] < GOOD {
                self.tried[index] = self.clock;
                self.clock += 1;
                count += usize::from(self.reconnect_cell(&cell));
            }
        }
        count
    }

    fn reconnect_cell(&mut self, cell: &[usize; 4]) -> bool {
        let mut best: Option<(f64, Change)> = None;
        let mut sets: Vec<Vec<usize>> = Vec::new();
        for &[a, b] in EDGE_VERTICES.iter().take(edge_count(self.dimension)) {
            sets.push(vec![cell[a], cell[b]]);
        }
        if self.dimension == 3 {
            let faces = (0..4).map(|f| facet_vertices(3, f).iter().map(|&v| cell[v]).collect());
            sets.extend(faces);
        }
        for selected in &sets {
            if selected.len() == 2 && self.curves.contains_key(&key(selected)) {
                continue;
            }
            let around = self.cells_with(selected);
            let current = self.worst(around.iter().copied());
            let mut candidates: Vec<usize> = around.iter().flat_map(|&c| self.cells[c]).collect();
            candidates.sort_unstable();
            candidates.dedup();
            candidates.retain(|v| *v != NONE && !selected.contains(v));
            let gain = best.as_ref().map_or(0.0, |(gain, _)| *gain);
            let mut limit = current + gain.max(least_gain(current));
            if limit >= 1.0 {
                continue;
            }
            for point in candidates {
                let is_better = around.iter().all(|&c| {
                    let cell = self.cells[c];
                    cell.contains(&point)
                        || selected.iter().all(|&v| {
                            let part = cell.map(|other| if other == v { point } else { other });
                            self.quality(&part) > limit
                        })
                });
                if !is_better {
                    continue;
                }
                let Some(change) = self.change(selected, point) else {
                    continue;
                };
                let is_possible = match &change.old_facets[..] {
                    [] => true,
                    [first, second] => {
                        selected.len() < self.dimension
                            && first.1 == second.1
                            && (first.0.contains(&point) || second.0.contains(&point))
                    }
                    _ => false,
                };
                if !is_possible || change.new.is_empty() {
                    continue;
                }
                let Some(quality) = self.new_quality(&change, limit) else {
                    continue;
                };
                if !self.keeps_shape(&change) || !self.keeps_size(&change) {
                    continue;
                }
                limit = quality;
                best = Some((quality - current, change));
            }
        }
        match best {
            Some((_, change)) => {
                self.apply(change);
                true
            }
            None => false,
        }
    }

    /// Whether the new cells fill the cavity, which differs a little at curved surfaces.
    fn keeps_size(&self, change: &Change) -> bool {
        let old: f64 = change
            .old
            .iter()
            .map(|&c| self.measure(&self.cells[c]))
            .sum();
        let new: f64 = change.new.iter().map(|(cell, _)| self.measure(cell)).sum();
        let is_bent = self.turn < FLAT_TURN && !change.old_facets.is_empty();
        let tolerance = if is_bent { 0.3 } else { 1e-9 };
        (new - old).abs() <= tolerance * old
    }

    /// Moves vertices where this improves the worst cell around them.
    fn smooth(&mut self) -> usize {
        let mut count = 0;
        for vertex in 0..self.points.len() {
            let is_free = !self.incident[vertex].is_empty() && self.places[vertex] != Place::Corner;
            if is_free && self.changed[vertex] > self.moved[vertex] {
                self.moved[vertex] = self.clock;
                self.clock += 1;
                count += usize::from(self.smooth_vertex(vertex));
            }
        }
        count
    }

    fn smooth_vertex(&mut self, vertex: usize) -> bool {
        let around = self.incident[vertex].clone();
        let current = self.worst(around.iter().copied());
        if current >= GOOD {
            return false;
        }
        let place = self.places[vertex];
        let position = self.points[vertex];
        let mut others: Vec<usize> = Vec::new();
        let mut facets: Vec<Key> = Vec::new();
        for &c in &around {
            let cell = self.cells[c];
            for &v in self.vertices(&cell) {
                let is_beside = match place {
                    Place::Curve(_) => self.curves.contains_key(&key(&[vertex, v])),
                    Place::Face(_) => self.places[v] != Place::Inside,
                    _ => true,
                };
                if v != vertex && is_beside {
                    others.push(v);
                }
            }
            if place != Place::Inside {
                for f in 0..=self.dimension {
                    let sides = facet_vertices(self.dimension, f).iter().map(|&v| cell[v]);
                    let facet = key(&sides.collect::<Vec<_>>());
                    if facet.contains(&vertex) && self.facets.contains_key(&facet) {
                        facets.push(facet);
                    }
                }
            }
        }
        if matches!(place, Place::Face(_)) {
            others.retain(|v| facets.iter().any(|facet| facet.contains(v)));
        }
        others.sort_unstable();
        others.dedup();
        if others.is_empty() {
            return false;
        }
        // Each neighbor prefers a distance of 1 in the metric.
        let metric = self.metrics[vertex];
        let sum = others.iter().fold([0.0; 3], |sum, &v| {
            let way = sub(position, self.points[v]);
            add(
                sum,
                add(self.points[v], scale(way, 1.0 / metric.length(way))),
            )
        });
        let mean = scale(sum, 1.0 / others.len() as f64);
        let step = sub(mean, position);
        let old_normals: Vec<Point> = facets.iter().map(|facet| self.normal(facet)).collect();
        let (old_metric, old_home) = (metric, self.homes[vertex]);
        let limit = self.turn;
        for factor in [1.0, 0.5, 0.2] {
            let target = add(position, scale(step, factor));
            let target = match place {
                Place::Face(face) => self.contour.on_face(face, target),
                Place::Curve(curve) => self.contour.on_curve(curve, target),
                _ => target,
            };
            self.points[vertex] = target;
            let (metric, home) = self.metric_at(target, old_home);
            self.metrics[vertex] = metric;
            self.homes[vertex] = home;
            let mut normals = facets.iter().zip(&old_normals);
            let qualities = around.iter().map(|&c| self.quality(&self.cells[c]));
            if normals.all(|(facet, old)| dot(self.normal(facet), *old) >= limit)
                && qualities.fold(f64::INFINITY, f64::min) > current + least_gain(current)
            {
                for &c in &around {
                    self.qualities[c] = self.quality(&self.cells[c]);
                    for &v in &self.cells[c][..=self.dimension] {
                        self.changed[v] = self.clock;
                    }
                }
                return true;
            }
        }
        self.points[vertex] = position;
        self.metrics[vertex] = old_metric;
        self.homes[vertex] = old_home;
        false
    }
}
