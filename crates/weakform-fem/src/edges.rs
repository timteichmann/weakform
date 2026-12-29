//! Iterative solver for fields on edges, such as a magnetic potential.
//!
//! Equations for the curl of such a field say nothing about gradients, which another field,
//! the gauge, determines instead. So the unknowns are divided into gradients of scalar
//! potentials together with the gauge, vector fields that are linear in each cell, and what
//! changes from cell to cell. Each part has a simple solver, and the number of iterations
//! hardly depends on the mesh.

use std::sync::Arc;

use weakform_linalg::{
    CsrMatrix, GmresOptions, Inner, Interpolation, Multigrid, MultigridOptions, Nested, Nodes,
    Preconditioner, Schwarz, SparseLu,
};
use weakform_mesh::{Point, unite};

use crate::Problem;
use crate::basis::Element;
use crate::coarse::bisect;
use crate::problem::FieldData;

/// Potentials with up to this number of unknowns are solved for with exact factors.
const DIRECT_POTENTIALS: usize = 15_000;
/// The same for fields on edges that are linear in each cell.
const DIRECT_VECTORS: usize = 15_000;
/// The same together with other fields. Above that, other solvers need even more memory.
const LARGEST_VECTORS: usize = 400_000;
/// How accurately larger ones are solved for.
const ACCURACY: GmresOptions = GmresOptions {
    tolerance: 1e-2,
    max_iterations: 30,
    restart: 30,
};
/// How accurately each part of an oscillation is solved for.
const PART_ACCURACY: GmresOptions = GmresOptions {
    tolerance: 0.1,
    max_iterations: 20,
    restart: 20,
};
/// Number of unknowns of the parts with incomplete factors.
const PART_SIZE: usize = 20_000;
/// Fraction that is added to the diagonal for the factors, as no gradient has any effect in
/// most equations.
const EXCESS: f64 = 0.1;
/// The same for the linear fields, among which only few have no effect.
const SMALL_EXCESS: f64 = 1e-3;
/// Potentials with a relative effect below this are not determined by the equations.
const NO_EFFECT: f64 = 1e-8;

/// Which equation determines a value of the potential.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Source {
    /// It is zero.
    None,
    /// The one that belongs to the field itself.
    Own,
    /// That of the gauge with this number.
    Gauge(usize),
}

/// Bodies in which a gauge does not exist.
struct Bodies {
    /// For each node, the one that stands for the whole surface of its body, if the gauge has
    /// an unknown value there.
    first: Vec<Option<usize>>,
    /// The number of the body of each node.
    parts: Vec<Option<usize>>,
}

/// The potentials whose gradients are part of the solution, and all gauges.
struct Potentials {
    /// The number of values, which come before those of the gauges.
    count: usize,
    positions: Vec<Point>,
    /// The values at the ends of each edge for those in its middle.
    ends: Vec<Option<[usize; 2]>>,
    interpolation: Interpolation,
    /// The place of the gauge at the same node.
    gauges: Vec<Option<usize>>,
    /// The first place on a body with a single value of the gauge. The potential there is
    /// that of the whole body, and those at its other places are relative to it.
    bodies: Vec<Option<usize>>,
    /// Places where the potential is zero because it is only known up to a constant.
    is_pinned: Vec<bool>,
    is_zero: Vec<bool>,
    /// What the diagonal of the equations for the curl would be if gradients had an effect.
    strengths: Vec<f64>,
}

impl Problem {
    /// Vectors that are linear in each cell, described by those at the corners: the parts
    /// of each unknown for corners and axes.
    pub(crate) fn linear_vectors(
        &self,
        field: &FieldData,
    ) -> impl Iterator<Item = (usize, Vec<(usize, f64)>)> {
        // Functions of a higher order do not contribute to linear ones.
        let element = field.element;
        let is_quadratic = element != Element::Edge;
        let mesh = &self.mesh;
        let edges = mesh.edges().len();
        let classes = self.vertex_classes(field);
        let positions = mesh.vertices();
        let first = field.offset;
        let own_classes = classes.clone();
        let on_edges = mesh
            .edges()
            .iter()
            .enumerate()
            .flat_map(move |(edge, &ends)| {
                let [a, b] = ends.map(|vertex| positions[vertex]);
                let part = |sign: f64| -> Vec<(usize, f64)> {
                    let entries = (0..3).flat_map(|axis| {
                        let half = (b[axis] - a[axis]) / 2.0;
                        let places = ends.map(|vertex| 3 * own_classes[vertex] + axis);
                        [(places[0], half), (places[1], sign * half)]
                    });
                    entries.collect()
                };
                let mean = (first + edge, part(1.0));
                // The part that changes along the edge.
                let slope = is_quadratic.then(|| (first + edges + edge, part(-1.0)));
                std::iter::once(mean).chain(slope)
            });
        let faces = if is_quadratic {
            mesh.triangle_count()
        } else {
            0
        };
        let on_faces = (0..faces).flat_map(move |face| {
            let mut corners = mesh.triangle_vertices(face);
            corners.sort_unstable();
            let values = face_values(corners.map(|vertex| positions[vertex]));
            let classes = corners.map(|vertex| classes[vertex]);
            [0, 1].map(|index| {
                let entries = (0..3).flat_map(|corner| {
                    let place = 3 * classes[corner];
                    (0..3).map(move |axis| (place + axis, values[corner][axis][index]))
                });
                (
                    first + element.triangle_node(mesh, face, index),
                    entries.collect(),
                )
            })
        });
        on_edges.chain(on_faces)
    }

    /// Vertices that take the place of each one where the mesh repeats itself.
    fn vertex_classes(&self, field: &FieldData) -> Vec<usize> {
        match field.united.is_empty() {
            true => (0..self.mesh.vertices().len()).collect(),
            false => self.mesh.vertex_classes(),
        }
    }

    /// Finds the gauge of each field on edges: a field at points that is only connected
    /// with that one.
    fn gauges(&self, matrix: &CsrMatrix, fixed: &[bool]) -> Option<Vec<(usize, Option<usize>)>> {
        let mut result: Vec<(usize, Option<usize>)> = Vec::new();
        for (index, field) in self.fields.iter().enumerate() {
            match field.element {
                Element::Edge | Element::QuadraticEdge => result.push((index, None)),
                Element::Linear | Element::Quadratic => {}
                _ => return None,
            }
        }
        for (index, field) in self.fields.iter().enumerate() {
            if !field.element.is_nodal() || field.stride != 1 || !field.copies.is_empty() {
                continue;
            }
            let rows = self.dof_range(field).filter(|&row| !fixed[row]);
            let mut connected = rows.flat_map(|row| {
                let (columns, values) = matrix.row(row);
                let entries = columns.iter().zip(values);
                let entries = entries.filter(|(_, value)| **value != 0.0);
                entries.map(|(&column, _)| column as usize)
            });
            let Some(column) = connected.next() else {
                continue;
            };
            let edge = result.iter_mut().find(|(edge, gauge)| {
                let range = self.dof_range(&self.fields[*edge]);
                gauge.is_none() && range.contains(&column)
            });
            let Some((edge, gauge)) = edge else {
                continue;
            };
            let potential = &self.fields[*edge];
            let expected = match potential.element {
                Element::QuadraticEdge => Element::Quadratic,
                _ => Element::Linear,
            };
            let range = self.dof_range(potential);
            if field.element == expected && connected.all(|column| range.contains(&column)) {
                *gauge = Some(index);
            }
        }
        Some(result)
    }

    fn potentials(
        &self,
        (index, gauge): (usize, Option<usize>),
        fixed: &[bool],
        scale: &[f64],
    ) -> Potentials {
        let mesh = &self.mesh;
        let (vertices, edges) = (mesh.vertices().len(), mesh.edges().len());
        let field = &self.fields[index];
        let is_quadratic = field.element == Element::QuadraticEdge;
        let classes = self.vertex_classes(field);
        let is_active = self.active_nodes(field);
        let mut positions = mesh.vertices().to_vec();
        let mut ends = vec![None; vertices];
        if is_quadratic {
            positions.extend((0..edges).map(|edge| mesh.edge_middle(edge)));
        }
        let count = positions.len();
        let mut rows: Vec<Vec<(usize, f64)>> = vec![Vec::new(); self.dof_count()];
        let mut is_zero = vec![false; count];
        let mut strengths = vec![0.0; count];
        let bodies = match gauge {
            Some(gauge) => self.bodies(&self.fields[gauge], fixed),
            None => Bodies {
                first: vec![None; count],
                parts: vec![None; count],
            },
        };
        let Bodies { first, parts } = bodies;
        for (edge, corners) in mesh.edges().iter().enumerate() {
            let [a, b] = corners.map(|vertex| classes[vertex]);
            let mut add = |node: usize, entries: &[(usize, f64)]| {
                let dof = field.offset + node;
                if !is_active[node] {
                    return;
                }
                if fixed[dof] {
                    // The potential does not change along it.
                    entries.iter().for_each(|&(place, _)| is_zero[place] = true);
                    return;
                }
                // The scale of the first function on the edge follows from the curl.
                let curl = scale[field.offset + edge].powi(-2);
                for (place, value) in relative(entries, &first) {
                    strengths[place] += value * value * curl;
                    rows[dof].push((place, value / scale[dof]));
                }
            };
            add(edge, &[(a, -1.0), (b, 1.0)]);
            if is_quadratic {
                ends.push(Some([a, b]));
                let middle = vertices + edge;
                add(edges + edge, &[(middle, 4.0), (a, -2.0), (b, -2.0)]);
            }
        }
        let gauges = (0..count)
            .map(|place| gauge.map(|_| count + place))
            .collect();
        if let Some(gauge) = gauge {
            for place in 0..count {
                let dof = self.fields[gauge].offset + place;
                if !fixed[dof] {
                    rows[dof] = vec![(count + place, 1.0 / scale[dof])];
                }
            }
        }
        let mut is_pinned = vec![false; count];
        if let Some(gauge) = gauge {
            let gauge = &self.fields[gauge];
            let is_active = self.active_nodes(gauge);
            // Bodies whose potential is known relative to others or to a boundary.
            let mut is_known = vec![false; count];
            for (place, part) in parts.iter().enumerate() {
                if let Some(part) = *part {
                    is_known[part] |= is_zero[place] || first[place].is_some();
                }
            }
            for place in (0..count).filter(|&place| strengths[place] > 0.0) {
                is_pinned[place] = match parts[place] {
                    Some(part) => !std::mem::replace(&mut is_known[part], true),
                    None => is_active[place] && fixed[gauge.offset + place] && !is_zero[place],
                };
            }
        }
        let width = if gauge.is_some() { 2 * count } else { count };
        Potentials {
            count,
            positions,
            ends,
            interpolation: Interpolation::new(width, rows.into_iter()),
            gauges,
            bodies: first,
            is_pinned,
            is_zero,
            strengths,
        }
    }

    /// The bodies on which a gauge has a single value, see [`Problem::float`].
    fn bodies(&self, gauge: &FieldData, fixed: &[bool]) -> Bodies {
        let count = self.node_count(gauge);
        let mut result = Bodies {
            first: vec![None; count],
            parts: vec![None; count],
        };
        let Some(domains) = &gauge.domains else {
            return result;
        };
        let mesh = &self.mesh;
        let mut parts = mesh.vertex_classes();
        parts.extend(parts.len()..count);
        let mut is_inside = vec![false; count];
        let mut pairs = Vec::new();
        for cell in (0..mesh.cell_count()).filter(|&c| !domains.contains(&mesh.cell_domain(c))) {
            let nodes = 0..gauge.element.local_count(mesh.dimension());
            let nodes = nodes.map(|local| gauge.element.node(mesh, cell, local));
            let nodes: Vec<usize> = nodes.collect();
            nodes.iter().for_each(|&node| is_inside[node] = true);
            pairs.extend(nodes.windows(2).map(|pair| [pair[0], pair[1]]));
        }
        unite(&mut parts, pairs);
        // Nodes on the surface refer to the one for the whole body.
        let is_active = self.active_nodes(gauge);
        let mut first = vec![None; count];
        for node in (0..count).filter(|&node| is_inside[node]) {
            let united = gauge.united.get(node).copied().unwrap_or(node);
            if united != node && is_active[united] && !fixed[gauge.offset + united] {
                first[parts[node]] = Some(united);
            }
        }
        for node in (0..count).filter(|&node| is_inside[node]) {
            result.first[node] = first[parts[node]];
            result.parts[node] = Some(parts[node]);
        }
        result
    }

    /// The solver for fields on edges, if it applies: nothing else determines them, as the
    /// rates of a wave would do.
    pub(crate) fn edge_solver(
        &self,
        matrix: &Arc<CsrMatrix>,
        fixed: &[bool],
        scale: &[f64],
    ) -> Option<Box<dyn Preconditioner>> {
        if self.has_single_unknowns() {
            let solve = |part: &Problem, matrix: &_, fixed: &[bool], scale: &[f64]| {
                part.edge_solver(matrix, fixed, scale)
            };
            return self.border(matrix, fixed, scale, solve);
        }
        let fields = self.gauges(matrix, fixed)?;
        match *fields.as_slice() {
            [field] => self.single_solver(matrix, fixed, scale, field, |_| false),
            [first, second] => self.oscillation(matrix, fixed, scale, [first, second]),
            _ => None,
        }
    }

    /// The solver for both parts of an oscillation, which currents connect.
    fn oscillation(
        &self,
        matrix: &Arc<CsrMatrix>,
        fixed: &[bool],
        scale: &[f64],
        fields: [(usize, Option<usize>); 2],
    ) -> Option<Box<dyn Preconditioner>> {
        let range = |(field, _): (usize, Option<usize>)| self.dof_range(&self.fields[field]);
        // Currents have positive entries for one of the parts.
        let [first, second] = fields.map(range);
        if first.len() != second.len() {
            return None;
        }
        let mut pairs = first.clone().zip(second.clone());
        let is_leading = pairs.all(|(a, b)| matrix.get(b, a) >= 0.0);
        let [leading, trailing] = match is_leading {
            true => fields,
            false => [fields[1], fields[0]],
        };
        let mut partners = vec![None; matrix.size()];
        partners[range(leading)]
            .iter_mut()
            .zip(range(trailing))
            .for_each(|(partner, dof)| *partner = Some(dof));
        if let (Some(a), Some(b)) = (leading.1, trailing.1) {
            let [a, b] = [a, b].map(|gauge| self.dof_range(&self.fields[gauge]));
            partners[a]
                .iter_mut()
                .zip(b)
                .for_each(|(partner, dof)| *partner = Some(dof));
        }
        let mut leaders = vec![None; matrix.size()];
        let mut is_same = leading.1.is_some() == trailing.1.is_some();
        for (dof, partner) in partners.iter().enumerate() {
            if let Some(partner) = *partner {
                leaders[partner] = Some(dof);
                let ratio = scale[dof] / scale[partner];
                is_same &= fixed[dof] == fixed[partner];
                is_same &= fixed[dof] || (ratio - 1.0).abs() < 1e-6;
            }
        }
        if !is_same {
            return None;
        }
        // The first part feels its own currents instead of those of the other one.
        let rows = (0..matrix.size()).map(|row| {
            if leaders[row].is_some() {
                return vec![(row as u32, 1.0)];
            }
            let (columns, values) = matrix.row(row);
            let entries = columns.iter().zip(values);
            let entries = entries.filter_map(|(&column, &value)| {
                match leaders[column as usize] {
                    // Other fields only feel the first part.
                    Some(_) if partners[row].is_none() => None,
                    Some(leader) => Some((leader as u32, -value)),
                    None => Some((column, value)),
                }
            });
            entries
                .filter(|&(column, value)| value != 0.0 || column as usize == row)
                .collect()
        });
        let single = Arc::new(from_rows(rows));
        let rows = (0..matrix.size()).map(|row| {
            if leaders[row].is_none() {
                return Vec::new();
            }
            let (columns, values) = matrix.row(row);
            let entries = columns.iter().copied().zip(values.iter().copied());
            entries
                .filter(|&(column, value)| partners[column as usize].is_some() && value != 0.0)
                .collect()
        });
        let currents = from_rows(rows);
        let fixed: Vec<bool> = fixed
            .iter()
            .zip(&leaders)
            .map(|(&is_fixed, leader)| is_fixed || leader.is_some())
            .collect();
        let is_left_out = |field: usize| field == trailing.0 || Some(field) == trailing.1;
        let solver = self.single_solver(&single, &fixed, scale, leading, is_left_out)?;
        let pairs = partners.iter().enumerate();
        Some(Box::new(Oscillation {
            currents,
            solver: Inner::new(single, solver, PART_ACCURACY),
            pairs: pairs.filter_map(|(a, b)| Some((a, (*b)?))).collect(),
        }))
    }

    /// The solver for one field on edges and all others except for some.
    fn single_solver(
        &self,
        matrix: &Arc<CsrMatrix>,
        fixed: &[bool],
        scale: &[f64],
        field: (usize, Option<usize>),
        is_left_out: impl Fn(usize) -> bool,
    ) -> Option<Box<dyn Preconditioner>> {
        let potentials = self.potentials(field, fixed, scale);
        let gradients = GradientSolver::new(matrix, &potentials)?;

        // The gauge only takes part in the solution for gradients.
        let is_left_out = |index: usize| Some(index) == field.1 || is_left_out(index);
        let (vectors, _) = self.corner_space(fixed, scale, is_left_out);
        let is_only_edges = vectors.width() == 3 * self.mesh.vertices().len();
        let uses_grids = is_only_edges && vectors.width() > DIRECT_VECTORS;
        if vectors.width() > LARGEST_VECTORS && !uses_grids {
            return None;
        }
        let mut numbers = vec![None; matrix.size()];
        let mut unknowns = Vec::new();
        for (index, field) in self.fields.iter().enumerate() {
            if !is_left_out(index) {
                for dof in self.dof_range(field) {
                    numbers[dof] = Some(unknowns.len());
                    unknowns.push(dof);
                }
            }
        }
        let on_edges = self.dof_range(&self.fields[field.0]);
        let rows = unknowns.iter().enumerate().map(|(index, &row)| {
            let (columns, values) = matrix.row(row);
            let entries = columns.iter().zip(values);
            let entries = entries.filter_map(|(&column, &value)| {
                let column = numbers[column as usize]?;
                let is_own = column == index;
                let factor = if is_own && on_edges.contains(&row) {
                    1.0 + EXCESS
                } else {
                    1.0
                };
                (value != 0.0 || is_own).then_some((column as u32, factor * value))
            });
            entries.collect()
        });
        let mut part = from_rows(rows);
        // Gradients may have no effect at all.
        for (index, _) in unknowns
            .iter()
            .enumerate()
            .filter(|(_, row)| on_edges.contains(row))
        {
            let missing = EXCESS - part.get(index, index);
            if missing > 0.0 {
                part.add(index, index, missing);
            }
        }
        let own = |part: Vec<usize>| part.into_iter().filter_map(|dof| numbers[dof]).collect();
        let parts: Vec<Vec<usize>> = self.compact_parts(PART_SIZE).into_iter().map(own).collect();
        let smoother = Selected {
            solver: Box::new(Schwarz::incomplete(&part, &parts, 0).ok()?),
            unknowns,
        };
        let smooth = Nested::new(matrix.clone(), Box::new(smoother), vectors, |mut matrix| {
            for row in 0..matrix.size() {
                let excess = SMALL_EXCESS * matrix.get(row, row).abs();
                matrix.add(row, row, excess);
            }
            let grids = uses_grids.then(|| vector_grids(&mut matrix)).flatten();
            grids.unwrap_or_else(|| Box::new(SparseLu::for_iterations(&matrix)))
        });
        Some(Box::new(Nested::with_coarse(
            matrix.clone(),
            Box::new(smooth),
            potentials.interpolation,
            Box::new(gradients),
        )))
    }
}

/// Describes a sum of potentials by those of whole bodies and those relative to them.
fn relative(entries: &[(usize, f64)], bodies: &[Option<usize>]) -> Vec<(usize, f64)> {
    let mut result: Vec<(usize, f64)> = Vec::with_capacity(2 * entries.len());
    let mut add =
        |place: usize, value: f64| match result.iter_mut().find(|(other, _)| *other == place) {
            Some((_, sum)) => *sum += value,
            None => result.push((place, value)),
        };
    for &(place, value) in entries {
        add(place, value);
        if let Some(body) = bodies[place].filter(|&body| body != place) {
            add(body, value);
        }
    }
    result.retain(|&(_, value)| value != 0.0);
    result
}

/// A solver for the three components of a vector at each vertex.
fn vector_grids(matrix: &mut CsrMatrix) -> Option<Box<dyn Preconditioner>> {
    let mut modes = vec![0.0; 3 * matrix.size()];
    for row in 0..matrix.size() {
        if matrix.get(row, row) > 0.0 {
            modes[3 * row + row % 3] = 1.0;
        } else {
            // Where all edges are fixed.
            matrix.add(row, row, 1.0);
        }
    }
    let nodes = Nodes {
        size: 3,
        unknowns: (0..matrix.size() as u32).collect(),
        mode_count: 3,
        modes,
    };
    let grids = Multigrid::new(matrix, &nodes, &MultigridOptions::default());
    Some(Box::new(grids.ok()?))
}

/// The unknowns on a face for a linear vector field, for each corner, axis and unknown.
///
/// What the unknowns on its edges describe is subtracted from the field at the center.
fn face_values(points: [Point; 3]) -> [[[f64; 2]; 3]; 3] {
    // Changes of the barycentric coordinates along two sides.
    const SLOPES: [[f64; 2]; 3] = [[-1.0, -1.0], [1.0, 0.0], [0.0, 1.0]];
    let edge = |[a, b]: [usize; 2], side: usize| (SLOPES[b][side] - SLOPES[a][side]) / 3.0;
    let bubble = |[a, b]: [usize; 2], side: usize| (SLOPES[a][side] + SLOPES[b][side]) / 3.0;
    let face = |index: usize, side: usize| edge([(index + 1) % 3, (index + 2) % 3], side) / 3.0;
    let determinant = face(0, 0) * face(1, 1) - face(1, 0) * face(0, 1);
    std::array::from_fn(|corner| {
        std::array::from_fn(|axis| {
            let rest = [0, 1].map(|side| {
                let whole = (points[side + 1][axis] - points[0][axis]) / 3.0;
                let ends = [[0, 1], [1, 2], [0, 2]].into_iter();
                let along = ends.map(|[a, b]| {
                    let half = (points[b][axis] - points[a][axis]) / 2.0;
                    let sign = match corner {
                        _ if corner == a => 1.0,
                        _ if corner == b => -1.0,
                        _ => return 0.0,
                    };
                    half * (edge([a, b], side) + sign * bubble([a, b], side))
                });
                whole - along.sum::<f64>()
            });
            [
                (rest[0] * face(1, 1) - face(1, 0) * rest[1]) / determinant,
                (face(0, 0) * rest[1] - rest[0] * face(0, 1)) / determinant,
            ]
        })
    })
}

/// Builds a matrix from the entries of each row, of which those in the same column are
/// added.
fn from_rows(rows: impl Iterator<Item = Vec<(u32, f64)>>) -> CsrMatrix {
    let mut starts = vec![0];
    let (mut columns, mut values) = (Vec::new(), Vec::new());
    for mut row in rows {
        row.sort_unstable_by_key(|&(column, _)| column);
        row.dedup_by(|next, last| {
            let is_same = next.0 == last.0;
            if is_same {
                last.1 += next.1;
            }
            is_same
        });
        columns.extend(row.iter().map(|&(column, _)| column));
        values.extend(row.iter().map(|&(_, value)| value));
        starts.push(columns.len());
    }
    let mut result = CsrMatrix::from_pattern(starts, columns);
    result.values_mut().copy_from_slice(&values);
    result
}

/// A preconditioner for some of the unknowns, which leaves the others at zero.
struct Selected {
    solver: Box<dyn Preconditioner>,
    unknowns: Vec<usize>,
}

impl Preconditioner for Selected {
    fn apply(&self, x: &mut [f64]) {
        let mut part: Vec<f64> = self.unknowns.iter().map(|&dof| x[dof]).collect();
        self.solver.apply(&mut part);
        x.fill(0.0);
        for (&dof, value) in self.unknowns.iter().zip(part) {
            x[dof] = value;
        }
    }
}

/// Solves the equations `K a - C b = f` and `C a + K b = g` for both parts of an oscillation
/// with a solver for `K + C`, almost as well for any strength of the currents `C`.
struct Oscillation {
    currents: CsrMatrix,
    solver: Inner,
    /// The unknowns of both parts.
    pairs: Vec<(usize, usize)>,
}

impl Preconditioner for Oscillation {
    fn apply(&self, x: &mut [f64]) {
        // The sum of both equations determines about the sum of both parts.
        let mut both = x.to_vec();
        for &(a, b) in &self.pairs {
            both[a] += both[b];
            both[b] = 0.0;
        }
        self.solver.apply(&mut both);
        let mut image = vec![0.0; x.len()];
        self.currents.multiply(&both, &mut image);
        let mut second = vec![0.0; x.len()];
        for &(a, b) in &self.pairs {
            second[a] = x[b] - image[b];
        }
        self.solver.apply(&mut second);
        x.copy_from_slice(&both);
        for &(a, b) in &self.pairs {
            x[a] = both[a] - second[a];
            x[b] = second[a];
        }
    }

    fn is_variable(&self) -> bool {
        true
    }
}

/// Solves for potentials and gauges, one after the other.
///
/// Where there is a gauge, its equations determine the potential. Gradients have hardly any
/// effect in the equations of the field, which determine the gauge.
struct GradientSolver {
    matrix: CsrMatrix,
    sources: Vec<Source>,
    gauge: Option<Box<dyn Preconditioner>>,
    potential: Box<dyn Preconditioner>,
}

impl GradientSolver {
    fn new(fine: &CsrMatrix, potentials: &Potentials) -> Option<Self> {
        let matrix = potentials.interpolation.reduce(fine);
        let sizes = &potentials.strengths;
        let is_empty = |row: usize| {
            let (columns, values) = matrix.row(row);
            let mut entries = columns.iter().zip(values);
            entries.all(|(&column, &value)| column as usize == row || value == 0.0)
        };
        let mut sources = Vec::with_capacity(potentials.count);
        for place in 0..potentials.count {
            let gauge = potentials.gauges[place].filter(|&gauge| !is_empty(gauge));
            let own = matrix.get(place, place);
            let limit = NO_EFFECT * sizes[place];
            sources.push(match gauge {
                _ if potentials.is_pinned[place] => Source::None,
                Some(_) if potentials.is_zero[place] => return None,
                Some(gauge) => Source::Gauge(gauge),
                None if potentials.is_zero[place] || sizes[place] == 0.0 => Source::None,
                None if own > limit => Source::Own,
                None if own >= -limit => Source::None,
                // Rates work against the curl, as in a wave.
                None => return None,
            });
        }
        // Something else may determine what these equations leave open.
        for (place, source) in sources.iter().enumerate() {
            let is_known = potentials.is_zero[place] || potentials.is_pinned[place];
            let is_used = !is_known && sizes[place] > 0.0;
            if *source == Source::None && is_used {
                let (columns, values) = matrix.row(place);
                let limit = NO_EFFECT * sizes[place];
                let mut entries = columns.iter().zip(values);
                let is_strong = |(&column, value): (&u32, &f64)| {
                    let column = column as usize;
                    column < potentials.count && value.abs() > limit.max(NO_EFFECT * sizes[column])
                };
                if entries.any(is_strong) {
                    return None;
                }
            }
        }
        let places = potentials.gauges.iter().enumerate();
        let mut potential_of = vec![None; matrix.size()];
        for (place, gauge) in places {
            if let Some(gauge) = gauge {
                potential_of[*gauge] = Some(place as u32);
            }
        }
        // Rows of the equations for potentials, and for gauges at the places of these.
        let rows = |for_gauge: bool| {
            let sources = &sources;
            let (matrix, potential_of) = (&matrix, &potential_of);
            let rows = sources.iter().enumerate().map(move |(place, source)| {
                let row = match (source, for_gauge) {
                    (Source::Gauge(_), true) | (Source::Own, false) => place,
                    (Source::Gauge(gauge), false) => *gauge,
                    _ => return vec![(place as u32, 1.0)],
                };
                let (columns, values) = matrix.row(row);
                let entries = columns.iter().zip(values);
                let entries = entries.filter_map(|(&column, &value)| {
                    let is_gauge = column as usize >= sources.len();
                    let column = if is_gauge {
                        potential_of[column as usize]?
                    } else {
                        column
                    };
                    let is_used = match sources[column as usize] {
                        Source::None => false,
                        Source::Gauge(_) => true,
                        Source::Own => !for_gauge,
                    };
                    (is_gauge == for_gauge && is_used && value != 0.0).then_some((column, value))
                });
                entries.collect()
            });
            from_rows(rows)
        };
        let has_gauge = sources.iter().any(|s| matches!(s, Source::Gauge(_)));
        let is_used = |for_gauge: bool| {
            let sources = sources.iter();
            let is_used = sources.map(|source| match source {
                Source::None => false,
                Source::Own => !for_gauge,
                Source::Gauge(_) => true,
            });
            is_used.collect::<Vec<bool>>()
        };
        let gauge = match has_gauge {
            true => Some(potentials.solver(rows(true), &is_used(true))?),
            false => None,
        };
        let potential = potentials.solver(rows(false), &is_used(false))?;
        Some(GradientSolver {
            matrix,
            sources,
            gauge,
            potential,
        })
    }
}

impl GradientSolver {
    /// Finds the gauge if the potential is known, and stores it in `result`.
    fn solve_gauge(&self, right: &[f64], result: &mut [f64]) {
        let Some(solver) = &self.gauge else {
            return;
        };
        let count = self.sources.len();
        result[count..].fill(0.0);
        let mut image = vec![0.0; right.len()];
        self.matrix.multiply(result, &mut image);
        let sources = self.sources.iter().enumerate();
        let mut gauge: Vec<f64> = sources
            .map(|(place, source)| match source {
                Source::Gauge(_) => right[place] - image[place],
                _ => 0.0,
            })
            .collect();
        solver.apply(&mut gauge);
        for (source, value) in self.sources.iter().zip(gauge) {
            if let Source::Gauge(place) = source {
                result[*place] = value;
            }
        }
    }
}

impl Preconditioner for GradientSolver {
    fn apply(&self, x: &mut [f64]) {
        let count = self.sources.len();
        let mut result = vec![0.0; x.len()];
        let mut image = vec![0.0; x.len()];
        if self.sources.contains(&Source::Own) {
            // There, the gauge has an effect on the potential as well.
            self.solve_gauge(x, &mut result);
            self.matrix.multiply(&result, &mut image);
        }
        let sources = self.sources.iter().enumerate();
        let mut potential: Vec<f64> = sources
            .map(|(place, source)| match source {
                Source::None => 0.0,
                Source::Own => x[place] - image[place],
                Source::Gauge(gauge) => x[*gauge],
            })
            .collect();
        self.potential.apply(&mut potential);
        result[..count].copy_from_slice(&potential);
        self.solve_gauge(x, &mut result);
        x.copy_from_slice(&result);
    }

    fn is_variable(&self) -> bool {
        self.potential.is_variable() || self.gauge.as_ref().is_some_and(|g| g.is_variable())
    }
}

impl Potentials {
    /// A solver for an equation like that of heat with a value at each place that is used.
    fn solver(&self, mut matrix: CsrMatrix, is_used: &[bool]) -> Option<Box<dyn Preconditioner>> {
        if matrix.size() <= DIRECT_POTENTIALS {
            return Some(Box::new(SparseLu::for_iterations(&matrix)));
        }
        // The equations come from different fields, so their sizes differ.
        let mut factors = Vec::with_capacity(matrix.size());
        for row in 0..matrix.size() {
            let factor = matrix.get(row, row).recip();
            if !factor.is_finite() {
                return None;
            }
            matrix.row_mut(row).1.iter_mut().for_each(|v| *v *= factor);
            factors.push(factor);
        }
        let mut corners = vec![None; matrix.size()];
        let mut width = 0;
        for (corner, ends) in corners.iter_mut().zip(&self.ends) {
            if ends.is_none() {
                *corner = Some(width);
                width += 1;
            }
        }
        let smooth = |matrix: CsrMatrix| -> Option<Box<dyn Preconditioner>> {
            if matrix.size() <= DIRECT_POTENTIALS {
                return Some(Box::new(SparseLu::for_iterations(&matrix)));
            }
            let nodes = Nodes {
                size: 1,
                unknowns: (0..matrix.size() as u32).collect(),
                mode_count: 1,
                modes: vec![1.0; matrix.size()],
            };
            let grids = Multigrid::new(&matrix, &nodes, &MultigridOptions::default());
            Some(Box::new(grids.ok()?))
        };
        let matrix = Arc::new(matrix);
        let solver = if width == matrix.size() {
            smooth(matrix.as_ref().clone())?
        } else {
            let mut places: Vec<usize> = (0..matrix.size()).collect();
            let count = matrix.size().div_ceil(PART_SIZE);
            let mut parts = Vec::with_capacity(count);
            bisect(&mut places, &self.positions, count, &mut parts);
            let parts: Vec<Vec<usize>> = parts.into_iter().map(<[usize]>::to_vec).collect();
            let smoother = Schwarz::incomplete(&matrix, &parts, 0).ok()?;
            let rows = (0..matrix.size()).map(|place| {
                let entries = match self.ends[place] {
                    _ if !is_used[place] => Vec::new(),
                    None => vec![(place, 1.0)],
                    Some([a, b]) => {
                        // The mean of both ends, relative to the body of this place.
                        let mut entries = relative(&[(a, 0.5), (b, 0.5)], &self.bodies);
                        if let Some(body) = self.bodies[place] {
                            entries.retain(|&(other, _)| other != body);
                        }
                        entries
                    }
                };
                let entries = entries.into_iter().filter(|&(corner, _)| is_used[corner]);
                let entries = entries.filter_map(|(place, value)| Some((corners[place]?, value)));
                entries.collect()
            });
            let interpolation = Interpolation::new(width, rows);
            let coarse = smooth(interpolation.reduce(&matrix))?;
            Box::new(Nested::with_coarse(
                matrix.clone(),
                Box::new(smoother),
                interpolation,
                coarse,
            ))
        };
        Some(Box::new(Scaled {
            factors,
            solver: Inner::new(matrix, solver, ACCURACY),
        }))
    }
}

/// Solves equations that have been multiplied with factors.
struct Scaled {
    factors: Vec<f64>,
    solver: Inner,
}

impl Preconditioner for Scaled {
    fn apply(&self, x: &mut [f64]) {
        x.iter_mut().zip(&self.factors).for_each(|(x, f)| *x *= f);
        self.solver.apply(x);
    }

    fn is_variable(&self) -> bool {
        true
    }
}
