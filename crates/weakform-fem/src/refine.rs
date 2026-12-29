//! Estimates of errors, and solutions on refined meshes.

use weakform_geometry::vector::{add, cross, dot, scale, sub};
use weakform_mesh::{DomainId, Point, Refinement};
use weakform_symbolic::{Expr, Part, sum};

use crate::basis::{MAX_FUNCTIONS, Tables};
use crate::problem::FieldData;
use crate::samples::{Samples, limited};
use crate::{Element, Error, Field, Problem, Region, State, cell_size};

/// Integrands are products of derivatives, which are at most linear.
const DEGREE: usize = 2;
/// Fields that vary less than this, relative to their values, are constant.
const CONSTANT: f64 = 1e-18;

/// Which part of a field an error refers to.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Measure {
    /// The gradient, or the curl for edge elements, as in most equations. For
    /// discontinuous elements, this is the same as [`Measure::Values`].
    Derivatives,
    /// The values, for fields such as a pressure whose gradient need not be accurate.
    Values,
}

/// Estimated squares of errors of a field in each cell.
#[derive(Clone, Debug)]
pub struct ErrorEstimate {
    pub squares: Vec<f64>,
    /// The square of the size of the exact quantity in each cell.
    pub sizes: Vec<f64>,
    /// The square of the size of the exact quantity in the whole mesh.
    pub scale: f64,
}

/// Corners of a part of a cell, of which only the first ones count in a plane.
type Simplex = [Point; 4];

/// A whole cell in its own coordinates.
const CORNERS: Simplex = [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

/// Barycentric coordinates.
fn weights(place: Point, dimension: usize) -> [f64; 4] {
    let mut result = [0.0; 4];
    result[1..=dimension].copy_from_slice(&place[..dimension]);
    result[0] = 1.0 - result[1..].iter().sum::<f64>();
    result
}

/// The volume of a part of a cell relative to that of the cell.
fn relative_volume(part: &Simplex, dimension: usize) -> f64 {
    let edge = |i: usize| {
        if i <= dimension {
            sub(part[i], part[0])
        } else {
            CORNERS[i]
        }
    };
    dot(edge(1), cross(edge(2), edge(3))).abs()
}

/// Collects the parts of a simplex where a linear function is positive.
fn clip(
    simplex: Simplex,
    count: usize,
    function: &impl Fn(Point) -> f64,
    parts: &mut Vec<Simplex>,
) {
    const ZERO: f64 = 1e-12;
    let values = simplex.map(function);
    let values = &values[..count];
    let is_positive = |value: &f64| *value > ZERO;
    let Some(positive) = values.iter().position(is_positive) else {
        return;
    };
    let Some(negative) = values.iter().position(|value| *value < -ZERO) else {
        parts.push(simplex);
        return;
    };
    let along = values[positive] / (values[positive] - values[negative]);
    let [a, b] = [simplex[positive], simplex[negative]];
    let cut = add(a, scale(sub(b, a), along));
    for end in [positive, negative] {
        let mut half = simplex;
        half[end] = cut;
        clip(half, count, function, parts);
    }
}

impl Problem {
    /// Estimates where a field is not resolved well by the mesh.
    ///
    /// Exact solutions have smooth derivatives within a domain, so jumps between cells
    /// measure the error of the gradient, or of the curl for edge elements. For
    /// discontinuous elements, jumps of the values measure the error of these. Fields that are
    /// constant up to rounding have no error.
    pub fn estimate_error(
        &self,
        state: &State,
        field: Field,
        measure: Measure,
    ) -> Result<ErrorEstimate, Error> {
        let data = &self.fields[field.id().0];
        let axes = 0..self.dimension();
        let components = 0..field.components();
        let normal = |axis: usize| Expr::normal(axis);
        let jump = |component: usize, axis: usize| {
            field.derivative(component, axis) - field.neighbor_derivative(component, axis)
        };
        let square = |x: Expr| x.pow(2.0);
        let (jumps, size) = if data.element.is_edge() {
            let pairs = || axes.clone().flat_map(|a| axes.clone().map(move |b| (a, b)));
            let across = |b: usize| {
                let others = axes.clone().filter(move |&a| a != b);
                square(sum(others.map(|a| normal(a) * (jump(b, a) - jump(a, b)))))
            };
            let curl = |(a, b)| square(field.derivative(b, a) - field.derivative(a, b));
            (
                sum(axes.clone().map(across)) * cell_size(),
                sum(pairs().filter(|(a, b)| a < b).map(curl)),
            )
        } else if data.element.is_nodal() {
            let across = |c: usize| square(sum(axes.clone().map(|a| normal(a) * jump(c, a))));
            let jumps = sum(components.clone().map(across)) * cell_size();
            let gradient = components
                .clone()
                .flat_map(|c| axes.clone().map(move |a| (c, a)));
            match measure {
                Measure::Derivatives => (
                    jumps,
                    sum(gradient.map(|(c, a)| square(field.derivative(c, a)))),
                ),
                // An error with a wavelength of a few cells.
                Measure::Values => (
                    jumps * square(cell_size() / 4.0),
                    self.variance(state, field, data)?,
                ),
            }
        } else {
            let across = |c: usize| square(field.value(c) - field.neighbor(c));
            (
                sum(components.clone().map(across)) * cell_size(),
                self.variance(state, field, data)?,
            )
        };
        let degree = data.element.degree().max(1) as f64;
        let factor = 1.0 / (24.0 * degree);
        let mut squares = vec![0.0; self.mesh.cell_count()];
        let mut sizes = vec![0.0; self.mesh.cell_count()];
        let (mut scale, mut values) = (0.0, 0.0);
        let value = sum(components.map(|c| square(field.value(c))));
        let width = square(cell_size());
        for domain in 0..self.mesh.domain_names().len() {
            let domain = DomainId(domain);
            if !self.is_active(field.id(), domain) {
                continue;
            }
            // Derivatives jump between materials, so facets there do not count.
            let facets = Region::InnerFacetsOf(domain);
            for (cell, value) in self.integrals(state, facets, &jumps, DEGREE)? {
                squares[cell] += factor * value;
            }
            let region = Region::Domain(domain);
            for (cell, value) in self.integrals(state, region, &size, DEGREE)? {
                sizes[cell] += value;
                scale += value;
            }
            let is_gradient = data.element.is_nodal() && measure == Measure::Derivatives;
            let share = if is_gradient {
                &value / &width
            } else {
                value.clone()
            };
            values += self.integrate(state, region, &share, DEGREE)?;
        }
        if !data.element.is_edge() && scale <= CONSTANT * values {
            squares.fill(0.0);
        }
        if data.typical_size > 0.0 {
            let is_gradient = data.element.is_edge()
                || data.element.is_nodal() && measure == Measure::Derivatives;
            let length = if is_gradient { self.mesh_length() } else { 1.0 };
            let volume = self.integrate(state, Region::Volume, &1.0.into(), DEGREE)?;
            scale = scale.max((data.typical_size / length).powi(2) * volume);
        }
        Ok(ErrorEstimate {
            squares,
            sizes,
            scale,
        })
    }

    /// The sum of the squares of the differences from the mean values.
    fn variance(&self, state: &State, field: Field, data: &FieldData) -> Result<Expr, Error> {
        let names = self.mesh.domain_names().len();
        let domains = (0..names)
            .map(DomainId)
            .filter(|&domain| self.is_active(field.id(), domain));
        let domains: Vec<Region> = domains.map(Region::Domain).collect();
        let total = |integrand: &Expr| -> Result<f64, Error> {
            let parts = domains.iter();
            parts
                .map(|&region| self.integrate(state, region, integrand, DEGREE))
                .sum()
        };
        let size = total(&1.0.into())?;
        let differences = (0..data.components)
            .map(|c| Ok((field.value(c) - total(&field.value(c))? / size).pow(2.0)))
            .collect::<Result<Vec<_>, Error>>()?;
        Ok(sum(differences))
    }

    /// Transfers a solution to this problem from one on a coarser mesh.
    ///
    /// Both problems have the same fields. Fields of edge elements and those with one value
    /// per facet are zero in the result.
    ///
    /// # Panics
    /// If the meshes or fields do not belong together.
    pub fn transfer(&self, coarse: &Problem, state: &State, refinement: &Refinement) -> State {
        assert_eq!(refinement.parents.len(), self.mesh.cell_count());
        let mut states = self.transfer_all(coarse, std::slice::from_ref(state), |cell, point| {
            (refinement.parents[cell], refinement.place(cell, point))
        });
        states.swap_remove(0)
    }

    /// Transfers solutions between two refinements of the same mesh, of which `new`
    /// belongs to this problem and `old` to the other one.
    ///
    /// Apart from that, this is the same as [`Problem::transfer`]. Where cells are united,
    /// integrals of discontinuous fields remain the same.
    ///
    /// # Panics
    /// If the meshes or fields do not belong together.
    pub fn transfer_between(
        &self,
        other: &Problem,
        states: &[State],
        new: &Refinement,
        old: &Refinement,
    ) -> Vec<State> {
        /// Finds the cell on the right side for values that jump.
        const INWARDS: f64 = 1e-6;
        assert_eq!(new.parents.len(), self.mesh.cell_count());
        assert_eq!(old.parents.len(), other.mesh.cell_count());
        let dimension = self.mesh.dimension();
        let count = new.parents.iter().chain(&old.parents).max();
        let children = old.children(count.map_or(0, |last| last + 1));
        let center = 1.0 / (dimension as f64 + 1.0);
        // Neighboring points are often in the same cell.
        let mut last = 0;
        let mut results = self.transfer_all(other, states, |cell, point| {
            let place = new.place(cell, point);
            let inner = std::array::from_fn(|axis| {
                if axis < dimension {
                    point[axis] + INWARDS * (center - point[axis])
                } else {
                    0.0
                }
            });
            let inner = new.place(cell, inner);
            let parent = new.parents[cell];
            let depth = |candidate: usize| {
                let place = old.place_within(candidate, inner);
                let rest = 1.0 - place[..dimension].iter().sum::<f64>();
                place[..dimension].iter().copied().fold(rest, f64::min)
            };
            if old.parents[last] != parent || depth(last) < 0.0 {
                let mut best = f64::NEG_INFINITY;
                for &candidate in &children[parent] {
                    let depth = depth(candidate);
                    if depth > best {
                        (best, last) = (depth, candidate);
                    }
                    if best >= 0.0 {
                        break;
                    }
                }
            }
            (last, old.place_within(last, place))
        });
        self.keep_integrals(other, states, &mut results, (new, old), &children);
        results
    }

    /// Projects discontinuous fields onto cells that share volume with several cells of
    /// another refinement, whose cells in each original one are `children`.
    fn keep_integrals(
        &self,
        other: &Problem,
        states: &[State],
        results: &mut [State],
        (new, old): (&Refinement, &Refinement),
        children: &[Vec<usize>],
    ) {
        if !self.fields.iter().any(|field| field.element.is_cellwise()) {
            return;
        }
        let dimension = self.mesh.dimension();
        let count = dimension + 1;
        let (mut own, mut others) = (Vec::new(), Vec::new());
        for cell in 0..self.mesh.cell_count() {
            // Places are given in the coordinates of the new cell.
            let weights_in = |part: usize, place: Point| {
                weights(old.place_within(part, new.place(cell, place)), dimension)
            };
            let parts = &children[new.parents[cell]];
            let is_whole = |&part: &usize| {
                let mut corners = CORNERS[..count].iter();
                corners.all(|&corner| weights_in(part, corner).iter().all(|&w| w >= -1e-12))
            };
            if parts.iter().any(is_whole) {
                continue;
            }
            // The volumes that the new cell shares with others.
            let mut pieces: Vec<(usize, Vec<Simplex>)> = Vec::new();
            for &part in parts {
                let mut common = vec![CORNERS];
                for side in 0..count {
                    let mut inside = Vec::new();
                    for piece in common {
                        clip(
                            piece,
                            count,
                            &|place| weights_in(part, place)[side],
                            &mut inside,
                        );
                    }
                    common = inside;
                }
                if !common.is_empty() {
                    pieces.push((part, common));
                }
            }
            for (field, source) in self.fields.iter().zip(&other.fields) {
                let domain = self.mesh.cell_domain(cell);
                let is_active = field.domains.as_ref().is_none_or(|d| d.contains(&domain));
                if !field.element.is_cellwise() || !is_active {
                    continue;
                }
                // Integrals of the products with the functions of both cells, relative to
                // the volume of the new one.
                let is_constant = field.element == Element::Constant;
                let is_sampled = field.element.is_sampled();
                let samples = is_sampled.then(|| Samples::of(field.element, dimension));
                let functions = if is_constant { 1 } else { count };
                let factor = 1.0 / (count * (count + 1)) as f64;
                let mut products: Vec<(usize, [[f64; 4]; 4])> = Vec::new();
                for (part, simplices) in &pieces {
                    let mut product = [[0.0; 4]; 4];
                    for piece in simplices {
                        let volume = relative_volume(piece, dimension);
                        if is_constant {
                            product[0][0] += volume;
                            continue;
                        }
                        let new = piece.map(|place| weights(place, dimension));
                        let old = piece.map(|place| weights_in(*part, place));
                        for (i, row) in product[..count].iter_mut().enumerate() {
                            for (j, value) in row[..count].iter_mut().enumerate() {
                                let corners = || 0..count;
                                let same: f64 = corners().map(|c| new[c][i] * old[c][j]).sum();
                                let first: f64 = corners().map(|c| new[c][i]).sum();
                                let second: f64 = corners().map(|c| old[c][j]).sum();
                                *value += volume * factor * (same + first * second);
                            }
                        }
                    }
                    products.push((*part, product));
                }
                own.clear();
                self.cell_dofs(field, cell, &mut own);
                for (state, result) in states.iter().zip(&mut *results) {
                    for (from, to) in [
                        (&state.values, &mut result.values),
                        (&state.rates, &mut result.rates),
                    ] {
                        for k in 0..field.stride {
                            let mut moments = [0.0; 4];
                            let mut known = Vec::new();
                            for (part, product) in &products {
                                others.clear();
                                other.cell_dofs(source, *part, &mut others);
                                let mut values = [0.0; 4];
                                if let Some(samples) = samples {
                                    let all = others.iter().skip(k).step_by(source.stride);
                                    let first = known.len();
                                    known.extend(all.map(|&dof| from[dof]));
                                    values = samples.corners(&known[first..]);
                                } else {
                                    for (j, value) in values[..functions].iter_mut().enumerate() {
                                        *value = from[others[j * source.stride + k]];
                                    }
                                }
                                for (moment, row) in moments.iter_mut().zip(product) {
                                    *moment +=
                                        row.iter().zip(&values).map(|(a, b)| a * b).sum::<f64>();
                                }
                            }
                            if is_constant {
                                to[own[k]] = moments[0];
                                continue;
                            }
                            // The inverse of the mass matrix is known.
                            let sum: f64 = moments.iter().sum();
                            for moment in &mut moments[..count] {
                                *moment = (*moment - sum / (count + 1) as f64) / factor;
                            }
                            if let Some(samples) = samples {
                                for (i, &place) in samples.points().iter().enumerate() {
                                    let shares = weights(place, dimension);
                                    let value = shares.iter().zip(&moments).map(|(a, b)| a * b);
                                    to[own[i * field.stride + k]] = limited(value.sum(), &known);
                                }
                                continue;
                            }
                            for (i, value) in moments[..count].iter().enumerate() {
                                to[own[i * field.stride + k]] = *value;
                            }
                        }
                    }
                }
            }
        }
    }

    /// The cells in which a field exists, and those with a facet on which it does.
    fn places_of(&self, field: &FieldData) -> impl Iterator<Item = (usize, Option<usize>)> {
        let domains = field.domains.as_ref();
        let is_active = move |cell: usize| {
            field.facets.is_none()
                && domains.is_none_or(|domains| domains.contains(&self.mesh.cell_domain(cell)))
        };
        let cells = (0..self.mesh.cell_count()).filter(move |&cell| is_active(cell));
        let facets = self.mesh.boundary_facets().iter();
        let facets = facets
            .filter(move |facet| field.beyond.contains(&facet.boundary) && !is_active(facet.cell));
        cells
            .map(|cell| (cell, None))
            .chain(facets.map(|facet| (facet.cell, Some(facet.facet))))
    }

    /// Evaluates solutions of another problem at the nodes of this one. `locate` finds
    /// the cell of the other mesh for reference coordinates in a cell of this one.
    pub(crate) fn transfer_all(
        &self,
        other: &Problem,
        states: &[State],
        mut locate: impl FnMut(usize, Point) -> (usize, Point),
    ) -> Vec<State> {
        assert!(states.iter().all(|state| other.fits(state)));
        assert_eq!(self.fields.len(), other.fields.len());
        let mut results: Vec<State> = states
            .iter()
            .map(|state| State {
                time: state.time,
                time_step: state.time_step,
                is_approaching: state.is_approaching,
                angular_frequency: state.angular_frequency,
                ..self.zero_state()
            })
            .collect();
        let dimension = self.mesh.dimension();
        let nodes = crate::basis::reference_nodes(dimension);
        let (mut own, mut others) = (Vec::new(), Vec::new());
        for (new, old) in self.fields.iter().zip(&other.fields) {
            assert!(new.element == old.element && new.stride == old.stride);
            if new.element.is_edge() || new.element == Element::Facet {
                continue;
            }
            let count = new.element.local_count(dimension);
            for (cell, facet) in self.places_of(new) {
                own.clear();
                self.cell_dofs(new, cell, &mut own);
                let locals = match facet {
                    Some(facet) => new.element.facet_nodes(dimension, facet),
                    None => (0..count).collect(),
                };
                for local in locals {
                    let node = match new.element {
                        Element::Constant | Element::Uniform => {
                            let center = 1.0 / (dimension as f64 + 1.0);
                            std::array::from_fn(|axis| if axis < dimension { center } else { 0.0 })
                        }
                        element if element.is_sampled() => {
                            Samples::of(element, dimension).points()[local]
                        }
                        _ => nodes[local],
                    };
                    let (source, place) = locate(cell, node);
                    others.clear();
                    other.cell_dofs(old, source, &mut others);
                    let functions: [f64; MAX_FUNCTIONS] = Tables::reference(dimension, place)
                        .functions(
                            old.element,
                            0,
                            Part::Value,
                            other.mesh.cell_vertices(source),
                        );
                    for k in 0..new.stride {
                        let target = own[local * new.stride + k];
                        if new.element.is_sampled() {
                            // Materials keep the range of what they remember.
                            let samples = Samples::of(new.element, dimension);
                            let value = |all: &[f64]| {
                                let values = others.iter().skip(k).step_by(old.stride);
                                let values: Vec<f64> = values.map(|&dof| all[dof]).collect();
                                samples.at(dimension, place, &values)
                            };
                            for (state, result) in states.iter().zip(&mut results) {
                                result.values[target] = value(&state.values);
                                result.rates[target] = value(&state.rates);
                            }
                            continue;
                        }
                        let value = |values: &[f64]| {
                            let terms = functions.iter().take(count).enumerate();
                            terms
                                .map(|(i, factor)| factor * values[others[i * old.stride + k]])
                                .sum()
                        };
                        for (state, result) in states.iter().zip(&mut results) {
                            result.values[target] = value(&state.values);
                            result.rates[target] = value(&state.rates);
                        }
                    }
                }
            }
        }
        results
    }
}
