//! Eigenvalues of the linearized equations.

use weakform_linalg::{CsrMatrix, GmresOptions, SparseLu, dot, gmres, norm, symmetric_eigen};

use crate::solve::{System, eliminate};
use crate::{Error, Field, Problem, State};

/// Which eigenvalues to compute.
#[derive(Clone, Debug)]
pub struct EigenOptions {
    pub count: usize,
    /// Those closest to this value are found.
    pub near: f64,
    /// Accepted relative error of the equations.
    pub tolerance: f64,
    /// Fields that may change, or none for all. The others keep their state.
    pub fields: Vec<Field>,
}

impl EigenOptions {
    /// The eigenvalues closest to zero.
    pub fn smallest(count: usize) -> Self {
        EigenOptions {
            count,
            near: 0.0,
            tolerance: 1e-8,
            fields: Vec::new(),
        }
    }
}

/// A solution that keeps its shape.
#[derive(Clone, Debug)]
pub struct Mode {
    pub eigenvalue: f64,
    /// The shape, whose largest value is 1.
    pub state: State,
}

/// Vectors that are found together, so that repeated eigenvalues are not missed.
const BLOCK: usize = 4;
/// Largest number of basis vectors in addition to four per eigenvalue.
const EXTRA: usize = 120;
/// How far the shift is from the requested value, relative to the smallest ratio of
/// the diagonals. It avoids an equation that has no solution.
const OFFSET: f64 = 1e-8;

/// Applies the inverse of `K - shift M`, followed by `M`.
struct Inverse {
    matrix: CsrMatrix,
    factors: SparseLu,
    scale: Vec<f64>,
}

impl Inverse {
    fn solve(&self, right: &[f64]) -> Result<Vec<f64>, Error> {
        let right: Vec<f64> = right.iter().zip(&self.scale).map(|(x, s)| x * s).collect();
        let mut result = vec![0.0; right.len()];
        let options = GmresOptions {
            tolerance: 1e-13,
            max_iterations: 20,
            restart: 20,
        };
        let outcome = gmres(&self.matrix, &self.factors, &right, &mut result, &options);
        if outcome.relative_residual.is_nan() || outcome.relative_residual > 1e-6 {
            return Err(Error::Singular);
        }
        for (x, s) in result.iter_mut().zip(&self.scale) {
            *x *= s;
        }
        Ok(result)
    }
}

/// Orthonormal vectors in the inner product of `M`, with their products with it.
#[derive(Default)]
struct Basis {
    vectors: Vec<Vec<f64>>,
    products: Vec<Vec<f64>>,
}

impl Basis {
    /// Adds the part of a vector that is new, unless there is none.
    fn add(&mut self, mut vector: Vec<f64>, mass: &CsrMatrix) -> bool {
        let mut product = vec![0.0; vector.len()];
        mass.multiply(&vector, &mut product);
        let start = dot(&vector, &product).max(0.0).sqrt();
        // Repeating the projection removes what rounding left behind.
        for _ in 0..3 {
            for (known, known_product) in self.vectors.iter().zip(&self.products) {
                let overlap = dot(known_product, &vector);
                for (x, k) in vector.iter_mut().zip(known) {
                    *x -= overlap * k;
                }
            }
        }
        mass.multiply(&vector, &mut product);
        let length = dot(&vector, &product).max(0.0).sqrt();
        if length <= 1e-10 * start || start == 0.0 {
            return false;
        }
        for x in vector.iter_mut().chain(&mut product) {
            *x /= length;
        }
        self.vectors.push(vector);
        self.products.push(product);
        true
    }

    /// A combination of the basis vectors.
    fn combine(&self, factors: &[f64]) -> Vec<f64> {
        let mut result = vec![0.0; self.vectors[0].len()];
        for (vector, factor) in self.vectors.iter().zip(factors) {
            for (x, v) in result.iter_mut().zip(vector) {
                *x += factor * v;
            }
        }
        result
    }
}

impl Problem {
    /// Finds small oscillations or decaying solutions around a state.
    ///
    /// The terms with time derivatives play the role of a mass: they are taken
    /// as `-λ` times the values. Heat storage thus gives the rates at which
    /// temperatures decay, and the density times the rate of a displacement gives
    /// the squares of the angular frequencies of a body. Prescribed values are
    /// kept constant.
    ///
    /// The equations must be symmetric. Modes are sorted by their eigenvalue;
    /// there may be fewer than requested if the problem has fewer.
    pub fn solve_eigen(&self, state: &State, options: &EigenOptions) -> Result<Vec<Mode>, Error> {
        let (stiffness, mass, fixed) = self.linearize(state, &options.fields)?;
        let size = self.dof_count();
        let free = fixed.iter().filter(|&&fixed| !fixed).count();
        // The smallest eigenvalue is below all these ratios. The largest one may be much
        // larger, for example with stiff supports.
        let ratios = (0..size).filter(|&i| !fixed[i] && mass.get(i, i) > 0.0);
        let ratio = ratios
            .map(|i| stiffness.get(i, i).abs() / mass.get(i, i))
            .filter(|&ratio| ratio > 0.0)
            .fold(f64::INFINITY, f64::min);
        if free == 0 || ratio.is_infinite() {
            return Err(Error::Eigenvalues(
                "the equations have no terms with time derivatives".to_owned(),
            ));
        }
        let shift = options.near - OFFSET * ratio;
        let mut matrix = stiffness;
        for row in 0..size {
            let (_, masses) = mass.row(row);
            let (_, values) = matrix.row_mut(row);
            for (value, mass) in values.iter_mut().zip(masses) {
                *value -= shift * mass;
            }
        }
        eliminate(&mut matrix, &fixed);
        let scale = self.scaling(&matrix);
        matrix.scale_symmetrically(&scale);
        let inverse = Inverse {
            factors: SparseLu::new(&matrix),
            matrix,
            scale,
        };

        let mut basis = Basis::default();
        // Start from arbitrary vectors that contain all modes.
        let mut seed = 1_u64;
        for _ in 0..BLOCK {
            let start: Vec<f64> = fixed
                .iter()
                .map(|&fixed| {
                    // A linear congruential generator.
                    seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
                    let random = (seed >> 33) as f64 / f64::from(u32::MAX) - 0.25;
                    if fixed { 0.0 } else { random }
                })
                .collect();
            let mut product = vec![0.0; size];
            mass.multiply(&start, &mut product);
            basis.add(inverse.solve(&product)?, &mass);
        }
        let limit = 4 * options.count + EXTRA;
        // Images of the basis vectors, and the operator in the basis.
        let mut images: Vec<Vec<f64>> = Vec::new();
        let mut projected: Vec<Vec<f64>> = Vec::new();
        loop {
            let added = images.len()..basis.vectors.len();
            for index in added.clone() {
                images.push(inverse.solve(&basis.products[index])?);
            }
            for row in &mut projected {
                row.resize(images.len(), 0.0);
            }
            projected.resize_with(images.len(), || vec![0.0; images.len()]);
            for j in added.clone() {
                for i in 0..=j {
                    let forward = dot(&basis.products[i], &images[j]);
                    let backward = dot(&basis.products[j], &images[i]);
                    let sum = forward.abs().max(backward.abs());
                    if (forward - backward).abs() > 1e-4 * sum
                        && sum > 1e-6 * dot(&basis.products[j], &images[j]).abs()
                    {
                        return Err(Error::Eigenvalues(
                            "the equations are not symmetric".to_owned(),
                        ));
                    }
                    projected[i][j] = (forward + backward) / 2.0;
                    projected[j][i] = projected[i][j];
                }
            }
            for index in added {
                basis.add(images[index].clone(), &mass);
            }
            let is_complete = basis.vectors.len() == images.len();
            if !is_complete && images.len() < 2 * options.count + BLOCK {
                continue;
            }

            // The largest eigenvalues of the inverse are the closest to the shift.
            let (values, vectors) = symmetric_eigen(&projected);
            let mut order: Vec<usize> = (0..values.len()).collect();
            order.sort_by(|&i, &j| values[j].abs().total_cmp(&values[i].abs()));
            order.truncate(options.count);
            let largest = order.first().map_or(0.0, |&i| values[i].abs());
            // Values that vanish belong to unknowns without mass.
            order.retain(|&i| values[i].abs() > 1e-12 * largest);
            // The error of a vector is the part of its image outside of the basis
            // before the last block was added.
            let known = images.len();
            let error = |&i: &usize| {
                let outside = basis.products[known..].iter().map(|product| {
                    let parts = images.iter().zip(&vectors[i]);
                    parts.map(|(image, x)| x * dot(product, image)).sum::<f64>()
                });
                outside.map(|x| x * x).sum::<f64>().sqrt() / values[i].abs()
            };
            if is_complete || order.iter().map(error).all(|e| e <= options.tolerance) {
                let mut modes: Vec<Mode> = order
                    .iter()
                    .map(|&i| Mode {
                        eigenvalue: shift + values[i].recip(),
                        state: State {
                            values: normalized(basis.combine(&vectors[i])),
                            rates: vec![0.0; size],
                            time: state.time,
                            time_step: state.time_step,
                            is_approaching: false,
                        },
                    })
                    .collect();
                modes.sort_by(|a, b| a.eigenvalue.total_cmp(&b.eigenvalue));
                return Ok(modes);
            }
            if images.len() > limit {
                return Err(Error::Eigenvalues(format!(
                    "no convergence after {} vectors",
                    images.len()
                )));
            }
        }
    }

    /// Derivatives of the equations by the values and by their rates, and which
    /// unknowns are prescribed. Prescribed ones have no rates.
    fn linearize(
        &self,
        state: &State,
        fields: &[Field],
    ) -> Result<(CsrMatrix, CsrMatrix, Vec<bool>), Error> {
        let mut state = state.clone();
        let mut fixed = self.apply_constraints(&mut state)?;
        state.rates.fill(0.0);
        for (index, data) in self.fields.iter().enumerate() {
            let is_free = fields.iter().any(|field| field.id().0 == index);
            if !fields.is_empty() && !is_free {
                fixed[self.dof_range(data)].fill(true);
            }
        }
        let mut system = System::new(self)?;
        let mut assemble = |factor: f64| {
            system.matrix.set_zero();
            let matrix = Some(&mut system.matrix);
            let factors = vec![factor; self.fields.len()];
            self.assemble(&system.kernels, &state, &factors, matrix);
            system.matrix.clone()
        };
        let stiffness = assemble(0.0);
        // The rates enter linearly, so any factor will do. This one makes both
        // parts similar in size, which keeps the difference accurate.
        let unit = assemble(1.0);
        let size = |matrix: &CsrMatrix| {
            (0..matrix.size())
                .map(|row| norm(matrix.row(row).1))
                .fold(0.0, f64::max)
        };
        let mut difference = 0.0_f64;
        for row in 0..stiffness.size() {
            for (a, b) in stiffness.row(row).1.iter().zip(unit.row(row).1) {
                difference = difference.max((a - b).abs());
            }
        }
        let factor = if difference > 0.0 {
            size(&stiffness).max(f64::MIN_POSITIVE) / difference
        } else {
            1.0
        };
        let mut mass = assemble(factor);
        for (row, fixed) in fixed.iter_mut().enumerate() {
            let (_, known) = stiffness.row(row);
            let (_, values) = mass.row_mut(row);
            *fixed |= values.iter().chain(known).all(|&value| value == 0.0);
            for (value, known) in values.iter_mut().zip(known) {
                *value = (*value - known) / factor;
            }
        }
        for row in 0..mass.size() {
            let (columns, values) = mass.row_mut(row);
            for (&column, value) in columns.iter().zip(values) {
                if fixed[row] || fixed[column as usize] {
                    *value = 0.0;
                }
            }
        }
        Ok((stiffness, mass, fixed))
    }
}

/// Scales a vector so that its largest entry becomes 1.
fn normalized(mut vector: Vec<f64>) -> Vec<f64> {
    let largest = vector
        .iter()
        .copied()
        .fold(0.0, |a: f64, b| if b.abs() > a.abs() { b } else { a });
    if largest != 0.0 {
        vector.iter_mut().for_each(|x| *x /= largest);
    }
    vector
}
