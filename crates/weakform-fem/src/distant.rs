//! Sources that depend on a field at distant facets, like the radiation between surfaces.

use std::thread;

use weakform_linalg::{CsrMatrix, thread_count};

use crate::assembly::{Piece, Residual};
use crate::problem::Region;
use crate::{BoundaryId, Field, Problem, State};

/// A source on facets that depends linearly on what all these facets emit, and lose.
pub struct DistantSource {
    pub field: Field,
    /// Cells with the index of their facet.
    pub facets: Vec<(usize, usize)>,
    /// What a facet receives per area for what another one emits per area, row by row.
    pub factors: Vec<f64>,
    /// What each facet receives per area in addition.
    pub constant: Vec<f64>,
    /// What is emitted per area for a value of the field, and its derivative.
    pub emission: fn(f64) -> [f64; 2],
    /// A factor for the emission of each facet.
    pub strengths: Vec<f64>,
}

/// A facet with its share in the integrals of the functions of a field.
struct PreparedFacet {
    cell: usize,
    /// Local functions that do not vanish there.
    functions: Vec<usize>,
    /// For each quadrature point its weight and the values of these functions.
    points: Vec<(f64, Vec<f64>)>,
    area: f64,
}

pub(crate) struct PreparedSource {
    source: DistantSource,
    facets: Vec<PreparedFacet>,
}

impl Problem {
    /// Adds a source with which distant facets act on each other.
    ///
    /// # Panics
    /// If the field is not a single continuous one or the sizes do not match.
    pub fn add_distant_source(&mut self, source: DistantSource) {
        let count = source.facets.len();
        assert!(
            source.factors.len() == count * count
                && source.constant.len() == count
                && source.strengths.len() == count
                && source.field.components() == 1
                && self.data(source.field).element.is_nodal()
        );
        let facets = self.prepare_facets(source.field, &source.facets);
        self.distant.push(PreparedSource { source, facets });
    }

    /// The areas of facets, given by a cell and the index of the facet, or of the rings
    /// that they stand for with axial symmetry.
    pub fn facet_areas(&self, field: Field, facets: &[(usize, usize)]) -> Vec<f64> {
        let facets = self.prepare_facets(field, facets);
        facets.iter().map(|facet| facet.area).collect()
    }

    fn prepare_facets(&self, field: Field, facets: &[(usize, usize)]) -> Vec<PreparedFacet> {
        let degree = self.quadrature_degree() + 2;
        let rules = self.rules(Region::Boundary(BoundaryId(0)), degree, degree);
        let layout = self.layout();
        let facets = facets.iter().map(|&(cell, facet)| {
            let piece = Piece {
                cell,
                facet: Some(facet),
                neighbor: None,
                touch: None,
            };
            let mut points = Vec::new();
            let mut side = self.side(cell);
            self.visit_points(
                &piece,
                false,
                &rules,
                &mut side,
                &mut None,
                |weight, _, side, _| {
                    let slot = field.value_slot(0);
                    let (values, _, _, count) = self.basis(&layout, side, slot);
                    points.push((weight, values[..count].to_vec()));
                },
            );
            let count = points[0].1.len();
            let is_used = |i: usize| points.iter().any(|(_, values)| values[i].abs() > 1e-12);
            let functions: Vec<usize> = (0..count).filter(|&i| is_used(i)).collect();
            for (_, values) in &mut points {
                *values = functions.iter().map(|&i| values[i]).collect();
            }
            PreparedFacet {
                cell,
                functions,
                area: points.iter().map(|(weight, _)| weight).sum(),
                points,
            }
        });
        facets.collect()
    }

    /// Unknowns of the functions of each facet.
    fn distant_dofs(&self, prepared: &PreparedSource) -> Vec<Vec<usize>> {
        let data = self.data(prepared.source.field);
        let facets = prepared.facets.iter().map(|facet| {
            let node = |&local: &usize| self.node(data, facet.cell, local);
            let nodes = facet.functions.iter().map(node);
            nodes.map(|node| data.offset + node * data.stride).collect()
        });
        facets.collect()
    }

    /// For each unknown of distant sources, all those it is coupled to.
    pub(crate) fn distant_couplings(&self) -> Vec<Vec<usize>> {
        let groups = self.distant.iter().map(|prepared| {
            let mut dofs: Vec<usize> = self.distant_dofs(prepared).into_iter().flatten().collect();
            dofs.sort_unstable();
            dofs.dedup();
            dofs
        });
        groups.collect()
    }

    pub(crate) fn add_distant_sources(
        &self,
        state: &State,
        residual: &mut Residual,
        mut matrix: Option<&mut CsrMatrix>,
    ) {
        for prepared in &self.distant {
            let PreparedSource { source, facets } = prepared;
            let count = facets.len();
            let dofs = self.distant_dofs(prepared);
            // The mean emission of each facet with its derivatives.
            let mut emitted = Vec::with_capacity(count);
            let mut slopes: Vec<Vec<f64>> = Vec::with_capacity(count);
            // The integral of each function.
            let mut shares: Vec<Vec<f64>> = Vec::with_capacity(count);
            for ((facet, dofs), strength) in facets.iter().zip(&dofs).zip(&source.strengths) {
                let mut total = 0.0;
                let mut slope = vec![0.0; dofs.len()];
                let mut share = vec![0.0; dofs.len()];
                for (weight, values) in &facet.points {
                    let pairs = values.iter().zip(dofs);
                    let value = pairs.map(|(value, &dof)| value * state.values[dof]).sum();
                    let [emission, derivative] = (source.emission)(value);
                    let factor = weight * strength / facet.area;
                    total += factor * emission;
                    for (i, (value, &dof)) in values.iter().zip(dofs).enumerate() {
                        slope[i] += factor * derivative * value;
                        share[i] += weight * value;
                        let lost = weight * strength * value;
                        residual.values[dof] += lost * emission;
                        residual.magnitudes[dof] += (lost * emission).abs();
                        if let Some(matrix) = matrix.as_deref_mut() {
                            for (other, &column) in values.iter().zip(dofs) {
                                matrix.add(dof, column, lost * derivative * other);
                            }
                        }
                    }
                }
                emitted.push(total);
                slopes.push(slope);
                shares.push(share);
            }
            for (i, dofs) in dofs.iter().enumerate() {
                let row = &source.factors[i * count..(i + 1) * count];
                let parts = row
                    .iter()
                    .zip(&emitted)
                    .map(|(factor, value)| factor * value);
                let received: f64 = source.constant[i] + parts.sum::<f64>();
                for (&dof, share) in dofs.iter().zip(&shares[i]) {
                    residual.values[dof] -= share * received;
                    residual.magnitudes[dof] += (share * received).abs();
                }
            }
            let Some(matrix) = matrix.as_deref_mut() else {
                continue;
            };
            // Facets that receive something at each unknown.
            let mut unknowns = dofs.concat();
            unknowns.sort_unstable();
            unknowns.dedup();
            let index = |dof: usize| unknowns.binary_search(&dof).expect("it is listed");
            let mut receivers: Vec<Vec<(usize, f64)>> = vec![Vec::new(); unknowns.len()];
            for (i, (dofs, shares)) in dofs.iter().zip(&shares).enumerate() {
                for (&dof, &share) in dofs.iter().zip(shares) {
                    receivers[index(dof)].push((i, share));
                }
            }
            let columns: Vec<Vec<usize>> = dofs
                .iter()
                .map(|dofs| dofs.iter().map(|&dof| index(dof)).collect())
                .collect();
            let compute = |receivers: &[(usize, f64)]| -> Vec<f64> {
                let mut row = vec![0.0; unknowns.len()];
                for j in 0..count {
                    let factors = receivers.iter();
                    let factor: f64 = factors
                        .map(|(i, share)| share * source.factors[i * count + j])
                        .sum();
                    if factor != 0.0 {
                        for (&column, slope) in columns[j].iter().zip(&slopes[j]) {
                            row[column] -= factor * slope;
                        }
                    }
                }
                row
            };
            let size = unknowns.len().div_ceil(thread_count()).max(1);
            let rows: Vec<Vec<f64>> = thread::scope(|scope| {
                let handles: Vec<_> = receivers
                    .chunks(size)
                    .map(|part| scope.spawn(|| part.iter().map(|r| compute(r)).collect::<Vec<_>>()))
                    .collect();
                let parts = handles.into_iter();
                parts
                    .flat_map(|handle| handle.join().expect("evaluation does not panic"))
                    .collect()
            });
            for (&dof, values) in unknowns.iter().zip(&rows) {
                let (pattern, entries) = matrix.row_mut(dof);
                // Both lists are sorted.
                let mut position = 0;
                for (&column, value) in unknowns.iter().zip(values) {
                    while pattern[position] as usize != column {
                        position += 1;
                    }
                    entries[position] += value;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Element, SolveOptions};
    use weakform_mesh::interval_mesh;
    use weakform_symbolic::Expr;

    #[test]
    fn distant_ends_exchange_what_they_emit() {
        // Each end of a rod receives half of the square of the value at the other end.
        // The value is 3 at the right end. The left end loses its own square.
        let mut problem = Problem::new(interval_mesh(0.0, 1.0, 4));
        let field = problem.add_field("u", 1, Element::Quadratic);
        let right = problem.mesh().boundary("x_max").unwrap();
        let slot = field.derivative_slot(0, 0);
        problem.add_term(Region::Volume, slot, field.derivative(0, 0));
        problem.constrain(field, 0, right, Expr::constant(3.0));
        let facets = problem.mesh().boundary_facets().iter();
        let facets = facets.map(|facet| (facet.cell, facet.facet)).collect();
        problem.add_distant_source(DistantSource {
            field,
            facets,
            factors: vec![0.0, 0.5, 0.5, 0.0],
            constant: vec![0.0; 2],
            emission: |u| [u * u, 2.0 * u],
            strengths: vec![1.0; 2],
        });
        let mut state = problem.zero_state();
        let report = problem.solve(&mut state, &SolveOptions::default()).unwrap();
        // The slope is 3 - u(0), so u(0)^2 - (3 - u(0)) = 9/2.
        let value = problem.evaluate(&state, &field.value(0), [0.0; 3]).unwrap();
        assert!(
            (value.unwrap() - (31f64.sqrt() - 1.0) / 2.0).abs() < 1e-10,
            "{value:?}"
        );
        assert!(report.newton_iterations <= 6, "{report:?}");
    }
}
