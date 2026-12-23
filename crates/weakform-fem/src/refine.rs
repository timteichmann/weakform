//! Estimates of errors, and solutions on refined meshes.

use weakform_mesh::{DomainId, Refinement};
use weakform_symbolic::{Expr, Part, sum};

use crate::basis::{MAX_FUNCTIONS, Tables};
use crate::problem::FieldData;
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
    /// The square of the size of the exact quantity in the whole mesh.
    pub scale: f64,
}

impl Problem {
    /// Estimates where a field is not resolved well by the mesh.
    ///
    /// Exact solutions have smooth derivatives within a domain, so jumps between cells
    /// measure the error of the gradient, or of the curl for edge elements. For
    /// discontinuous elements, jumps of the values measure the error of these.
    /// Fields that are constant up to rounding have no error.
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
            scale += self.integrate(state, region, &size, DEGREE)?;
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
        Ok(ErrorEstimate { squares, scale })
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
    /// Both problems have the same fields. Fields of edge elements are zero in the
    /// result.
    ///
    /// # Panics
    /// If the meshes or fields do not belong together.
    pub fn transfer(&self, coarse: &Problem, state: &State, refinement: &Refinement) -> State {
        assert!(coarse.fits(state) && self.fields.len() == coarse.fields.len());
        assert_eq!(refinement.parents.len(), self.mesh.cell_count());
        let mut result = State {
            time: state.time,
            time_step: state.time_step,
            is_approaching: state.is_approaching,
            ..self.zero_state()
        };
        let dimension = self.dimension();
        let nodes = crate::basis::reference_nodes(dimension);
        let (mut own, mut others) = (Vec::new(), Vec::new());
        for (new, old) in self.fields.iter().zip(&coarse.fields) {
            assert!(new.element == old.element && new.stride == old.stride);
            if new.element.is_edge() {
                continue;
            }
            for (cell, &parent) in refinement.parents.iter().enumerate() {
                let domain = self.mesh.cell_domain(cell);
                if new.domains.as_ref().is_some_and(|d| !d.contains(&domain)) {
                    continue;
                }
                own.clear();
                self.cell_dofs(new, cell, &mut own);
                others.clear();
                coarse.cell_dofs(old, parent, &mut others);
                let corners = &refinement.corners[cell];
                for local in 0..new.element.local_count(dimension) {
                    let node = match new.element {
                        Element::Constant | Element::Uniform => [1.0 / (dimension as f64 + 1.0); 3],
                        _ => nodes[local],
                    };
                    let place = std::array::from_fn(|i| {
                        let along =
                            (0..dimension).map(|d| node[d] * (corners[d + 1][i] - corners[0][i]));
                        corners[0][i] + along.sum::<f64>()
                    });
                    let functions: [f64; MAX_FUNCTIONS] = Tables::reference(dimension, place)
                        .functions(
                            old.element,
                            0,
                            Part::Value,
                            coarse.mesh.cell_vertices(parent),
                        );
                    for k in 0..new.stride {
                        let target = own[local * new.stride + k];
                        for (source, result) in [
                            (&state.values, &mut result.values),
                            (&state.rates, &mut result.rates),
                        ] {
                            let count = old.element.local_count(dimension);
                            result[target] = (0..count)
                                .map(|i| functions[i] * source[others[i * old.stride + k]])
                                .sum();
                        }
                    }
                }
            }
        }
        result
    }
}
