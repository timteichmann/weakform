//! Sources that depend on a field at distant facets, like the radiation between surfaces.

use std::sync::{Arc, Mutex};

use weakform_kernels::map;
use weakform_linalg::{CsrMatrix, dot};
use weakform_mesh::{Point, facet_vertices};
use weakform_symbolic::Expr;

use crate::assembly::{Piece, Remote, Residual};
use crate::problem::Region;
use crate::{BoundaryId, Error, Field, Problem, State};

/// A source on facets that depends linearly on what all these facets emit, and lose.
pub struct DistantSource {
    pub field: Field,
    /// Cells with the index of their facet.
    pub facets: Vec<(usize, usize)>,
    /// The number of the patch that each facet belongs to. The mean emission of a patch
    /// counts for others, and what it receives is spread evenly.
    pub patches: Vec<usize>,
    /// How patches act on each other in the initial shape.
    pub exchange: Exchange,
    /// How this changes if they move.
    pub movement: Option<Movement>,
    /// What is emitted per area for a value of the field, and its derivative.
    pub emission: fn(f64) -> [f64; 2],
    /// A factor for the emission of each facet.
    pub strengths: Vec<f64>,
}

/// How patches of facets act on each other.
#[derive(Clone, Debug)]
pub struct Exchange {
    /// What a patch receives per area for what another one emits per area, row by row.
    pub factors: Vec<f64>,
    /// What each patch receives per area in addition.
    pub constant: Vec<f64>,
}

/// Computes how patches act on each other from the corners of all facets of a [`Movement`]
/// and the areas of those of the source, or tells why this is impossible.
pub type Views = dyn Fn(&[Vec<Point>], &[f64]) -> Result<Exchange, String> + Send + Sync;

/// Facets of a [`DistantSource`] that move.
pub struct Movement {
    /// Cells with the index of their facet and the displacement there, if they move: first
    /// all facets of the source, then others that matter for the views.
    pub facets: Vec<(usize, usize, Option<Field>)>,
    /// How much larger the area of each facet of the source has become, if it moves.
    pub growth: Vec<Option<Expr>>,
    pub views: Box<Views>,
}

/// The exchange for the shape in some state.
struct Current {
    corners: Vec<Vec<Point>>,
    /// For each facet of the source the areas that its quadrature points stand for.
    weights: Vec<Vec<f64>>,
    /// The area of the patch of each facet.
    areas: Vec<f64>,
    exchange: Exchange,
}

/// A facet with its share in the integrals of the functions of a field.
struct PreparedFacet {
    cell: usize,
    /// Local functions that do not vanish there.
    functions: Vec<usize>,
    /// For each quadrature point its weight and the values of these functions.
    points: Vec<(f64, Vec<f64>)>,
}

impl PreparedFacet {
    fn weights(&self) -> Vec<f64> {
        self.points.iter().map(|(weight, _)| *weight).collect()
    }
}

pub(crate) struct PreparedSource {
    source: DistantSource,
    facets: Vec<PreparedFacet>,
    current: Mutex<Arc<Current>>,
}

impl DistantSource {
    /// The area of the patch of each facet for the areas of all facets.
    fn patch_areas(&self, areas: &[f64]) -> Vec<f64> {
        let mut sums = vec![0.0; self.exchange.constant.len()];
        for (&patch, area) in self.patches.iter().zip(areas) {
            sums[patch] += area;
        }
        self.patches.iter().map(|&patch| sums[patch]).collect()
    }
}

/// The area of each facet for the weights of its points.
fn total_areas(weights: &[Vec<f64>]) -> Vec<f64> {
    weights.iter().map(|weights| weights.iter().sum()).collect()
}

impl PreparedSource {
    fn current(&self) -> Arc<Current> {
        Arc::clone(&self.current.lock().expect("nothing panics with it"))
    }
}

impl Problem {
    /// Adds a source with which distant facets act on each other.
    ///
    /// # Panics
    /// If the field is not a single continuous one or the sizes do not match.
    pub fn add_distant_source(&mut self, source: DistantSource) {
        let count = source.exchange.constant.len();
        assert!(
            source.exchange.factors.len() == count * count
                && source.patches.iter().all(|&patch| patch < count)
                && source.patches.len() == source.facets.len()
                && source.strengths.len() == source.facets.len()
                && source.field.components() == 1
                && self.data(source.field).element.is_nodal()
        );
        let facets = self.prepare_facets(source.field, &source.facets);
        let weights: Vec<Vec<f64>> = facets.iter().map(PreparedFacet::weights).collect();
        let current = Current {
            corners: match &source.movement {
                Some(movement) => self.current_corners(movement, None),
                None => Vec::new(),
            },
            areas: source.patch_areas(&total_areas(&weights)),
            weights,
            exchange: source.exchange.clone(),
        };
        self.distant.push(Arc::new(PreparedSource {
            source,
            facets,
            current: Mutex::new(Arc::new(current)),
        }));
    }

    /// The areas of facets, given by a cell and the index of the facet, or of the rings
    /// that they stand for with axial symmetry.
    pub fn facet_areas(&self, field: Field, facets: &[(usize, usize)]) -> Vec<f64> {
        let facets = self.prepare_facets(field, facets);
        let weights: Vec<Vec<f64>> = facets.iter().map(PreparedFacet::weights).collect();
        total_areas(&weights)
    }

    /// Whether distant sources depend on the shape.
    pub(crate) fn has_moving_sources(&self) -> bool {
        self.distant.iter().any(|d| d.source.movement.is_some())
    }

    /// Corners of the facets of a movement, initially or for a state.
    fn current_corners(&self, movement: &Movement, state: Option<&State>) -> Vec<Vec<Point>> {
        let facets = movement.facets.iter().map(|&(cell, facet, field)| {
            let vertices = self.mesh().cell_vertices(cell);
            let corners = facet_vertices(self.mesh.dimension(), facet);
            let corner = |&local: &usize| {
                let mut point = self.mesh().vertices()[vertices[local]];
                if let Some((field, state)) = field.zip(state) {
                    let data = self.data(field);
                    let first = data.offset + self.node(data, cell, local) * data.stride;
                    for component in 0..field.components() {
                        point[component] += state.values[first + component];
                    }
                }
                point
            };
            corners.iter().map(corner).collect()
        });
        facets.collect()
    }

    /// Makes distant sources fit to the shape in a state if any of their facets has moved
    /// by more than `tolerance` times its size since this was done last. Returns the largest
    /// movement compared to the size if so.
    pub(crate) fn update_distant_sources(
        &self,
        state: &State,
        tolerance: f64,
    ) -> Result<Option<f64>, Error> {
        let mut largest = None;
        for prepared in &self.distant {
            let Some(movement) = &prepared.source.movement else {
                continue;
            };
            let old = prepared.current();
            let corners = self.current_corners(movement, Some(state));
            let distance = |a: &Point, b: &Point| {
                let squares = a.iter().zip(b).map(|(a, b)| (a - b).powi(2));
                squares.sum::<f64>().sqrt()
            };
            let moved = corners.iter().zip(&old.corners).map(|(new, old)| {
                let size = match old.as_slice() {
                    [first, .., last] => distance(first, last),
                    _ => self.mean_cell_length(),
                };
                let moves = new.iter().zip(old).map(|(a, b)| distance(a, b));
                moves.fold(0.0, f64::max) / size
            });
            let moved = moved.fold(0.0, f64::max);
            // States without a value are not solutions anyway.
            if !moved.is_finite() || moved <= tolerance {
                continue;
            }
            let weights = self.current_weights(prepared, movement, state)?;
            let areas = total_areas(&weights);
            let exchange = (movement.views)(&corners, &areas).map_err(Error::Exchange)?;
            *prepared.current.lock().expect("nothing panics with it") = Arc::new(Current {
                corners,
                weights,
                areas: prepared.source.patch_areas(&areas),
                exchange,
            });
            largest = Some(moved.max(largest.unwrap_or(0.0)));
        }
        Ok(largest)
    }

    /// The weights of quadrature points for the areas in a state.
    fn current_weights(
        &self,
        prepared: &PreparedSource,
        movement: &Movement,
        state: &State,
    ) -> Result<Vec<Vec<f64>>, Error> {
        let facets = prepared.facets.iter().zip(&prepared.source.facets);
        let facets = facets.zip(&movement.growth);
        facets
            .map(|((facet, &place), growth)| {
                let mut weights = facet.weights();
                if let Some(growth) = growth {
                    let values = self.evaluate_on_facet(state, growth, place, self.facet_degree());
                    for (weight, value) in weights.iter_mut().zip(values?) {
                        *weight *= value;
                    }
                }
                Ok(weights)
            })
            .collect()
    }

    fn facet_degree(&self) -> usize {
        self.quadrature_degree() + 2
    }

    fn prepare_facets(&self, field: Field, facets: &[(usize, usize)]) -> Vec<PreparedFacet> {
        let degree = self.facet_degree();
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

    pub(crate) fn add_distant_sources(
        &self,
        state: &State,
        residual: &mut Residual,
        mut matrix: Option<&mut CsrMatrix>,
    ) {
        for prepared in &self.distant {
            let PreparedSource { source, facets, .. } = &**prepared;
            let current = prepared.current();
            let Exchange { factors, constant } = &current.exchange;
            let count = facets.len();
            let dofs = self.distant_dofs(prepared);
            // The mean emission of each patch, and the derivatives for each facet.
            let mut emitted = vec![0.0; constant.len()];
            let mut slopes: Vec<Vec<f64>> = Vec::with_capacity(count);
            // The integral of each function.
            let mut shares: Vec<Vec<f64>> = Vec::with_capacity(count);
            let parts = facets.iter().zip(&dofs).zip(&source.strengths);
            let parts = parts.zip(&source.patches);
            for ((((facet, dofs), strength), &patch), (weights, area)) in
                parts.zip(current.weights.iter().zip(&current.areas))
            {
                let mut total = 0.0;
                let mut slope = vec![0.0; dofs.len()];
                let mut share = vec![0.0; dofs.len()];
                for ((_, values), weight) in facet.points.iter().zip(weights) {
                    let pairs = values.iter().zip(dofs);
                    let value = pairs.map(|(value, &dof)| value * state.values[dof]).sum();
                    let [emission, derivative] = (source.emission)(value);
                    let factor = weight * strength / area;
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
                emitted[patch] += total;
                slopes.push(slope);
                shares.push(share);
            }
            let rows = factors.chunks_exact(emitted.len()).zip(constant);
            let received: Vec<f64> = rows.map(|(row, c)| c + dot(row, &emitted)).collect();
            for ((dofs, shares), &patch) in dofs.iter().zip(&shares).zip(&source.patches) {
                let received = received[patch];
                for (&dof, share) in dofs.iter().zip(shares) {
                    residual.values[dof] -= share * received;
                    residual.magnitudes[dof] += (share * received).abs();
                }
            }
            if matrix.is_some() {
                residual.remote.push(Box::new(Reception {
                    current,
                    patches: source.patches.clone(),
                    dofs,
                    slopes,
                    shares,
                }));
            }
        }
    }
}

/// How much what facets receive changes with the values at all of them.
struct Reception {
    current: Arc<Current>,
    /// The patch of each facet.
    patches: Vec<usize>,
    /// Unknowns of the functions of each facet.
    dofs: Vec<Vec<usize>>,
    /// Derivatives of the mean emission of the patch of each facet.
    slopes: Vec<Vec<f64>>,
    /// The integral of each function.
    shares: Vec<Vec<f64>>,
}

impl Reception {
    /// All unknowns once, and the places of those of each facet among them.
    fn unknowns(&self) -> (Vec<usize>, Vec<Vec<usize>>) {
        let mut unknowns = self.dofs.concat();
        unknowns.sort_unstable();
        unknowns.dedup();
        let index = |dof: &usize| unknowns.binary_search(dof).expect("it is listed");
        let places = self.dofs.iter();
        let places = places.map(|dofs| dofs.iter().map(index).collect());
        let places = places.collect();
        (unknowns, places)
    }
}

impl Remote for Reception {
    fn add_entries(&self, rows: &mut [Vec<(u32, f64)>]) {
        let factors = &self.current.exchange.factors;
        let count = self.current.exchange.constant.len();
        let (unknowns, places) = self.unknowns();
        // Patches that receive something at each unknown.
        let mut receivers: Vec<Vec<(usize, f64)>> = vec![Vec::new(); unknowns.len()];
        let facets = self.patches.iter().zip(places.iter().zip(&self.shares));
        for (&i, (places, shares)) in facets {
            for (&place, &share) in places.iter().zip(shares) {
                receivers[place].push((i, share));
            }
        }
        let entries = map(unknowns.len(), |place| {
            let mut row = vec![0.0; unknowns.len()];
            let facets = self.patches.iter().zip(places.iter().zip(&self.slopes));
            for (&j, (places, slopes)) in facets {
                let parts = receivers[place].iter();
                let factor: f64 = parts.map(|(i, share)| share * factors[i * count + j]).sum();
                for (&column, slope) in places.iter().zip(slopes) {
                    row[column] -= factor * slope;
                }
            }
            row
        });
        for (&dof, values) in unknowns.iter().zip(entries) {
            let entries = unknowns.iter().map(|&column| column as u32).zip(values);
            rows[dof].extend(entries.filter(|&(_, value)| value != 0.0));
        }
    }

    fn add_product(&self, x: &[f64], y: &mut [f64]) {
        let count = self.current.exchange.constant.len();
        let mut emitted = vec![0.0; count];
        for ((dofs, slopes), &patch) in self.dofs.iter().zip(&self.slopes).zip(&self.patches) {
            let parts = dofs.iter().zip(slopes);
            emitted[patch] += parts.map(|(&dof, slope)| slope * x[dof]).sum::<f64>();
        }
        let received = map(count, |i| {
            let factors = &self.current.exchange.factors;
            dot(&factors[i * count..(i + 1) * count], &emitted)
        });
        for ((dofs, shares), &patch) in self.dofs.iter().zip(&self.shares).zip(&self.patches) {
            let received = received[patch];
            for (&dof, share) in dofs.iter().zip(shares) {
                y[dof] -= share * received;
            }
        }
    }

    fn dense_count(&self) -> usize {
        self.unknowns().0.len().pow(2)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Element, SolveOptions};
    use weakform_mesh::interval_mesh;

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
            patches: vec![0, 1],
            exchange: Exchange {
                factors: vec![0.0, 0.5, 0.5, 0.0],
                constant: vec![0.0; 2],
            },
            movement: None,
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
