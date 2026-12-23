//! Coarse space for the linear solver.

use weakform_linalg::Aggregate;
use weakform_mesh::Point;

use crate::Problem;
use crate::basis::Element;
use crate::problem::FieldData;

const NODES_PER_PART: usize = 50;

impl Problem {
    /// Groups nearby unknowns and describes the shapes of smooth errors on each group.
    ///
    /// These are constants and, for vector fields, also rigid rotations, which
    /// cost no elastic energy. `scale` is the scaling applied to the unknowns.
    pub(crate) fn aggregates(&self, fixed: &[bool], scale: &[f64]) -> Vec<Aggregate> {
        // Vectors with one component per dimension also get rotations.
        let axes: &[usize] = match self.dimension() {
            1 => &[],
            2 => &[2],
            _ => &[0, 1, 2],
        };
        let mode_count = |field: &FieldData| {
            let is_vector = field.components == self.dimension() && field.element.is_nodal();
            field.components + if is_vector { axes.len() } else { 0 }
        };
        let positions: Vec<Point> = (0..Element::Quadratic.node_count(&self.mesh))
            .map(|node| Element::Quadratic.node_position(&self.mesh, node))
            .collect();
        let count = (positions.len() / NODES_PER_PART).max(1);
        let mut nodes: Vec<usize> = (0..positions.len()).collect();
        let mut parts = Vec::with_capacity(count);
        bisect(&mut nodes, &positions, count, &mut parts);

        let vertices = self.mesh.vertices();
        let mut aggregates = Vec::new();
        for part in parts {
            let center: Point = std::array::from_fn(|axis| {
                part.iter().map(|&n| positions[n][axis]).sum::<f64>() / part.len() as f64
            });
            for field in &self.fields {
                let mut aggregate = Aggregate {
                    dofs: Vec::new(),
                    modes: vec![Vec::new(); mode_count(field)],
                };
                if field.element.is_edge() {
                    // Constant vectors, integrated along each edge. For the second
                    // order, these are the first values.
                    let edges = part.iter().filter_map(|n| n.checked_sub(vertices.len()));
                    for edge in edges {
                        let dof = field.offset + edge;
                        if fixed[dof] {
                            continue;
                        }
                        aggregate.dofs.push(dof);
                        let [a, b] = self.mesh.edges()[edge].map(|v| vertices[v]);
                        for (axis, mode) in aggregate.modes.iter_mut().enumerate() {
                            mode.push((b[axis] - a[axis]) / scale[dof]);
                        }
                    }
                }
                if !field.element.is_nodal() {
                    aggregates.push(aggregate);
                    continue;
                }
                let own = field.element.node_count(&self.mesh);
                let nodes = part.iter().filter(|&&n| n < own);
                let copies = |place: usize| {
                    let copies = field.copies.iter().enumerate();
                    copies
                        .filter(move |(_, original)| **original == place)
                        .map(move |(i, _)| own + i)
                };
                let nodes = nodes.flat_map(|&n| {
                    std::iter::once((n, n)).chain(copies(n).map(move |copy| (n, copy)))
                });
                for (place, node) in nodes {
                    let arm: Point = std::array::from_fn(|a| positions[place][a] - center[a]);
                    for component in 0..field.components {
                        let dof = field.offset + node * field.components + component;
                        if fixed[dof] {
                            continue;
                        }
                        aggregate.dofs.push(dof);
                        for (index, mode) in aggregate.modes.iter_mut().enumerate() {
                            let value = if index < field.components {
                                if index == component { 1.0 } else { 0.0 }
                            } else {
                                // Rotation about an axis: the cross product with the arm.
                                let axis = axes[index - field.components];
                                match (component + 3 - axis) % 3 {
                                    1 => -arm[(axis + 2) % 3],
                                    2 => arm[(axis + 1) % 3],
                                    _ => 0.0,
                                }
                            };
                            mode.push(value / scale[dof]);
                        }
                    }
                }
                aggregates.push(aggregate);
            }
        }
        aggregates
    }

    /// Divides all unknowns into compact parts with roughly `size` ones each.
    pub(crate) fn compact_parts(&self, size: usize) -> Vec<Vec<usize>> {
        let mut positions = Vec::new();
        let mut unknowns = Vec::new();
        for field in &self.fields {
            for node in 0..self.node_count(field) {
                positions.push(self.node_position(field, node));
                let first = field.offset + node * field.stride;
                unknowns.push(first..first + field.stride);
            }
        }
        let count = self.dof_count().div_ceil(size);
        let mut nodes: Vec<usize> = (0..positions.len()).collect();
        let mut parts = Vec::with_capacity(count);
        bisect(&mut nodes, &positions, count, &mut parts);
        parts
            .iter()
            .map(|part| part.iter().flat_map(|&n| unknowns[n].clone()).collect())
            .collect()
    }
}

impl Problem {
    /// The unknowns of each cell, in compact parts with roughly `size` cells each. Only
    /// for discontinuous fields.
    pub(crate) fn compact_cells(&self, size: usize) -> Vec<Vec<Vec<usize>>> {
        let count = self.mesh.cell_count();
        let positions: Vec<Point> = (0..count)
            .map(|cell| {
                let vertices = self.mesh.cell_vertices(cell);
                let scale = 1.0 / vertices.len() as f64;
                std::array::from_fn(|axis| {
                    let values = vertices.iter().map(|&v| self.mesh.vertices()[v][axis]);
                    scale * values.sum::<f64>()
                })
            })
            .collect();
        let mut cells: Vec<usize> = (0..count).collect();
        let mut parts = Vec::new();
        bisect(&mut cells, &positions, count.div_ceil(size), &mut parts);
        let unknowns = |&cell: &usize| {
            let mut dofs = Vec::new();
            for field in &self.fields {
                self.cell_dofs(field, cell, &mut dofs);
            }
            dofs
        };
        parts
            .iter()
            .map(|part| part.iter().map(unknowns).collect())
            .collect()
    }
}

/// Splits nodes into `count` compact parts of similar size.
fn bisect<'a>(
    nodes: &'a mut [usize],
    positions: &[Point],
    count: usize,
    parts: &mut Vec<&'a [usize]>,
) {
    if count == 1 {
        parts.push(nodes);
        return;
    }
    let extent = |axis: usize| {
        let values = nodes.iter().map(|&n| positions[n][axis]);
        values.clone().fold(f64::NEG_INFINITY, f64::max) - values.fold(f64::INFINITY, f64::min)
    };
    let longest = (0..3)
        .max_by(|&a, &b| extent(a).total_cmp(&extent(b)))
        .expect("there are three axes");
    let middle = nodes.len() * (count / 2) / count;
    // Ties are broken by index to keep the result independent of the algorithm.
    nodes.select_nth_unstable_by(middle, |&a, &b| {
        positions[a][longest]
            .total_cmp(&positions[b][longest])
            .then(a.cmp(&b))
    });
    let (left, right) = nodes.split_at_mut(middle);
    bisect(left, positions, count / 2, parts);
    bisect(right, positions, count - count / 2, parts);
}
