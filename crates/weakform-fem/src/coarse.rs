//! Coarse space for the linear solver.

use weakform_linalg::Aggregate;
use weakform_mesh::Point;

use crate::{Order, Problem};

const NODES_PER_PART: usize = 50;
/// Bounds the size of the coarse system, which is solved densely.
const MAX_COARSE_SIZE: usize = 1200;

impl Problem {
    /// Groups nearby unknowns and describes the shapes of smooth errors on each group.
    ///
    /// These are constants and, for vector fields, also rigid rotations, which
    /// cost no elastic energy. `scale` is the scaling applied to the unknowns.
    pub(crate) fn aggregates(&self, fixed: &[bool], scale: &[f64]) -> Vec<Aggregate> {
        let mode_count = |components| if components == 3 { 6 } else { components };
        let modes_per_part: usize = self.fields().iter().map(|f| mode_count(f.components)).sum();
        let positions: Vec<Point> = (0..self.node_count(Order::Quadratic))
            .map(|node| self.node_position(node))
            .collect();
        let count = (positions.len() / NODES_PER_PART)
            .min(MAX_COARSE_SIZE / modes_per_part)
            .max(1);
        let mut nodes: Vec<usize> = (0..positions.len()).collect();
        let mut parts = Vec::with_capacity(count);
        bisect(&mut nodes, &positions, count, &mut parts);

        let mut aggregates = Vec::new();
        for part in parts {
            let center: Point = std::array::from_fn(|axis| {
                part.iter().map(|&n| positions[n][axis]).sum::<f64>() / part.len() as f64
            });
            for field in self.fields() {
                let mut aggregate = Aggregate {
                    dofs: Vec::new(),
                    modes: vec![Vec::new(); mode_count(field.components)],
                };
                for &node in part.iter().filter(|&&n| n < self.node_count(field.order)) {
                    let arm: Point = std::array::from_fn(|a| positions[node][a] - center[a]);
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
                                let axis = index - field.components;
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
