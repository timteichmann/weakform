//! Coarse space for the linear solver.

use std::collections::HashMap;

use weakform_linalg::{Aggregate, Interpolation, Nodes};
use weakform_mesh::{EDGE_VERTICES, Point};

use crate::Problem;
use crate::basis::Element;
use crate::problem::FieldData;

const NODES_PER_PART: usize = 50;

impl Problem {
    /// Groups nearby unknowns and describes the shapes of smooth errors on each group.
    ///
    /// These are constants and, for vector fields, also rigid rotations, which
    /// cost no elastic energy. `scale` is the scaling applied to the unknowns. With
    /// `corners`, only the unknowns at the corners of cells take part, by the numbers
    /// given there.
    pub(crate) fn aggregates(
        &self,
        fixed: &[bool],
        scale: &[f64],
        corners: Option<&[Option<u32>]>,
    ) -> Vec<Aggregate> {
        let number = |dof: usize| match corners {
            Some(corners) => corners[dof].map(|corner| corner as usize),
            None => Some(dof),
        };
        // Vectors with one component per dimension also get rotations.
        let axes: &[usize] = match self.mesh.dimension() {
            1 => &[],
            2 => &[2],
            _ => &[0, 1, 2],
        };
        let mode_count = |field: &FieldData| {
            let is_vector = field.components == self.mesh.dimension() && field.element.is_nodal();
            field.components + if is_vector { axes.len() } else { 0 }
        };
        let point_count = match corners {
            Some(_) => self.mesh.vertices().len(),
            None => Element::Quadratic.node_count(&self.mesh),
        };
        let positions: Vec<Point> = (0..point_count)
            .map(|node| Element::Quadratic.node_position(&self.mesh, node))
            .collect();
        let count = (positions.len() / NODES_PER_PART).max(1);
        let mut nodes: Vec<usize> = (0..positions.len()).collect();
        let mut parts = Vec::with_capacity(count);
        bisect(&mut nodes, &positions, count, &mut parts);

        // The copies of each node of a field.
        let copies = self.fields.iter().map(|field| {
            let mut copies: HashMap<usize, Vec<usize>> = HashMap::new();
            for (index, &original) in field.copies.iter().enumerate() {
                copies.entry(original).or_default().push(index);
            }
            copies
        });
        let copies: Vec<_> = copies.collect();
        let vertices = self.mesh.vertices();
        let mut aggregates = Vec::new();
        for part in parts {
            let center: Point = std::array::from_fn(|axis| {
                part.iter().map(|&n| positions[n][axis]).sum::<f64>() / part.len() as f64
            });
            for (field, copies) in self.fields.iter().zip(&copies) {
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
                let number_of = |node: usize| match &field.facets {
                    Some(facets) => facets.number(node),
                    None => Some(node),
                };
                let nodes = part.iter().filter(|&&n| n < own);
                let copies = |place: usize| {
                    let copies: &[usize] = copies.get(&place).map_or(&[], Vec::as_slice);
                    copies.iter().map(move |i| own + i)
                };
                let nodes = nodes.flat_map(|&n| {
                    let first = number_of(n).map(|number| (n, number));
                    first
                        .into_iter()
                        .chain(copies(n).map(move |copy| (n, copy)))
                });
                for (place, node) in nodes {
                    let arm: Point = std::array::from_fn(|a| positions[place][a] - center[a]);
                    for component in 0..field.components {
                        let dof = field.offset + node * field.components + component;
                        let Some(number) = number(dof).filter(|_| !fixed[dof]) else {
                            continue;
                        };
                        aggregate.dofs.push(number);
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

    /// The unknowns at each point of the mesh with the shapes of smooth errors, for
    /// fields that only have values at points.
    /// Fields without equations have no part in it.
    ///
    /// `with_rotations` adds rigid rotations of vector fields.
    pub(crate) fn nodes(&self, fixed: &[bool], scale: &[f64], with_rotations: bool) -> Nodes {
        let axes: &[usize] = match self.mesh.dimension() {
            _ if !with_rotations => &[],
            1 => &[],
            2 => &[2],
            _ => &[0, 1, 2],
        };
        let fields: Vec<&FieldData> = self.solved_fields().collect();
        let own_count = |field: &FieldData| field.element.node_count(&self.mesh);
        let shared = fields
            .iter()
            .map(|field| own_count(field))
            .max()
            .unwrap_or(0);
        let copies: usize = fields.iter().map(|field| field.copies.len()).sum();
        let size = fields.iter().map(|field| field.stride).sum();
        let is_vector = |field: &FieldData| field.components == self.mesh.dimension();
        let mode_count = fields
            .iter()
            .map(|field| field.components + if is_vector(field) { axes.len() } else { 0 })
            .sum();
        let vertices = self.mesh.vertices();
        let center: Point = std::array::from_fn(|axis| {
            vertices.iter().map(|vertex| vertex[axis]).sum::<f64>() / vertices.len() as f64
        });
        let mut unknowns = vec![u32::MAX; (shared + copies) * size];
        let mut modes = vec![0.0; unknowns.len() * mode_count];
        let (mut slot, mut mode, mut next_copy) = (0, 0, shared);
        for field in fields {
            let own = own_count(field);
            for node in 0..self.node_count(field) {
                let place = if node < own {
                    node
                } else {
                    next_copy + node - own
                };
                let position = self.node_position(field, node);
                let arm: Point = std::array::from_fn(|axis| position[axis] - center[axis]);
                for component in 0..field.components {
                    let dof = field.offset + node * field.stride + component;
                    let index = place * size + slot + component;
                    unknowns[index] = dof as u32;
                    if fixed[dof] {
                        continue;
                    }
                    let modes = &mut modes[index * mode_count + mode..];
                    modes[component] = scale[dof].recip();
                    if is_vector(field) {
                        for (&axis, value) in axes.iter().zip(&mut modes[field.components..]) {
                            // The cross product with the arm.
                            *value = match (component + 3 - axis) % 3 {
                                1 => -arm[(axis + 2) % 3] / scale[dof],
                                2 => arm[(axis + 1) % 3] / scale[dof],
                                _ => 0.0,
                            };
                        }
                    }
                }
            }
            next_copy += field.copies.len();
            slot += field.stride;
            mode += field.components + if is_vector(field) { axes.len() } else { 0 };
        }
        Nodes {
            size,
            unknowns,
            mode_count,
            modes,
        }
    }

    /// How unknowns between the corners of cells follow from those at the corners for a
    /// field that is linear in each cell, with the numbers of the latter.
    ///
    /// Fields without values at corners have no part in it, except for those on edges. These
    /// follow from vectors at the corners, which have no numbers. Fields for which
    /// `is_left_out` holds have no part either.
    pub(crate) fn corner_space(
        &self,
        fixed: &[bool],
        scale: &[f64],
        is_left_out: impl Fn(usize) -> bool,
    ) -> (Interpolation, Vec<Option<u32>>) {
        let vertices = self.mesh.vertices().len();
        let mut corners = vec![None; self.dof_count()];
        let mut width = 0;
        let fields = || {
            let fields = self.fields.iter().enumerate();
            let fields = fields.filter(|(index, _)| !is_left_out(*index));
            fields.map(|(_, field)| field)
        };
        let nodal = || fields().filter(|field| field.element.is_nodal());
        for field in nodal() {
            let own = field.element.node_count(&self.mesh);
            for node in 0..self.node_count(field) {
                let original = match &field.facets {
                    Some(facets) if node == facets.void() => continue,
                    Some(facets) => facets.nodes[node],
                    None => node
                        .checked_sub(own)
                        .map_or(node, |copy| field.copies[copy]),
                };
                if original < vertices {
                    for component in 0..field.stride {
                        let dof = field.offset + node * field.stride + component;
                        corners[dof] = Some(width);
                        width += 1;
                    }
                }
            }
        }
        // The corners at the ends of each edge.
        let mut ends = vec![[u32::MAX; 2]; self.dof_count()];
        let dimension = self.mesh.dimension();
        for field in nodal().filter(|field| field.element == Element::Quadratic) {
            for cell in 0..self.mesh.cell_count() {
                for local in dimension + 1..field.element.local_count(dimension) {
                    let edge = EDGE_VERTICES[local - dimension - 1];
                    let node = self.node(field, cell, local);
                    let neighbors = edge.map(|corner| self.node(field, cell, corner));
                    for component in 0..field.stride {
                        let dof = |node| field.offset + node * field.stride + component;
                        ends[dof(node)] = neighbors.map(|node| dof(node) as u32);
                    }
                }
            }
        }
        let mut on_edges = HashMap::new();
        for field in fields().filter(|field| field.element.is_edge()) {
            for (dof, vector) in self.linear_vectors(field) {
                let entries = vector.into_iter().filter(|(_, value)| *value != 0.0);
                let entries = entries.map(|(place, value)| (width as usize + place, value));
                on_edges.insert(dof, entries.collect::<Vec<_>>());
            }
            width += 3 * vertices as u32;
        }
        let rows = (0..self.dof_count()).map(|dof| {
            if let Some(entries) = on_edges.get(&dof) {
                let entries = entries.iter().filter(|_| !fixed[dof]);
                return entries
                    .map(|&(place, value)| (place, value / scale[dof]))
                    .collect();
            }
            let entry = |corner: usize, value: f64| {
                let column = corners[corner].expect("ends are corners") as usize;
                (column, value * scale[corner] / scale[dof])
            };
            match ends[dof] {
                _ if fixed[dof] => Vec::new(),
                _ if corners[dof].is_some() => vec![entry(dof, 1.0)],
                [u32::MAX, _] => Vec::new(),
                ends => {
                    let free = ends.iter().filter(|&&end| !fixed[end as usize]);
                    free.map(|&end| entry(end as usize, 0.5)).collect()
                }
            }
        });
        (Interpolation::new(width as usize, rows), corners)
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
    /// The unknowns of each cell, in compact parts with roughly `size` cells each.
    ///
    /// This is meant for discontinuous fields. Others, whose values are known, share unknowns
    /// between cells, of which the first one gets them.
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
        let mut is_free = vec![true; self.dof_count()];
        let mut unknowns = |&cell: &usize| {
            let mut dofs = Vec::new();
            for field in &self.fields {
                self.cell_dofs(field, cell, &mut dofs);
            }
            dofs.retain(|&dof| std::mem::take(&mut is_free[dof]));
            dofs
        };
        let parts = parts.iter();
        let mut blocks: Vec<Vec<Vec<usize>>> = parts
            .map(|part| part.iter().map(&mut unknowns).collect())
            .collect();
        blocks
            .iter_mut()
            .for_each(|part| part.retain(|b| !b.is_empty()));
        // Nodes without a cell
        let rest = (0..is_free.len()).filter(|&dof| is_free[dof]);
        blocks[0].extend(rest.map(|dof| vec![dof]));
        blocks
    }
}

/// Splits nodes into `count` compact parts of similar size.
pub(crate) fn bisect<'a>(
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

#[cfg(test)]
mod tests {
    use crate::{Element, Problem};
    use weakform_mesh::box_mesh;

    #[test]
    fn every_unknown_belongs_to_one_block() {
        let mut problem = Problem::new(box_mesh([1.0; 3], [3, 2, 2]));
        problem.add_field("gas", 5, Element::Constant);
        problem.add_field("given", 1, Element::Quadratic);
        let parts = problem.compact_cells(20);
        assert!(parts.len() > 1);
        let mut unknowns: Vec<usize> = parts.into_iter().flatten().flatten().collect();
        unknowns.sort_unstable();
        assert!(unknowns.into_iter().eq(0..problem.dof_count()));
    }
}
