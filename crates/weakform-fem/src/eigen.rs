//! Eigenvalues of the linearized equations.

use weakform_linalg::{
    Analysis, CsrMatrix, GmresOptions, SparseLu, dot, gmres, norm, symmetric_eigen,
};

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
    /// Whether the terms with time derivatives may have any sign, while the others are those
    /// of a stable body. The smallest positive eigenvalues are found then, for example those
    /// for buckling.
    pub is_indefinite: bool,
}

impl EigenOptions {
    /// The eigenvalues closest to zero.
    pub fn smallest(count: usize) -> Self {
        EigenOptions {
            count,
            near: 0.0,
            tolerance: 1e-8,
            fields: Vec::new(),
            is_indefinite: false,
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

/// Vectors that are found together, which finds repeated eigenvalues faster.
const BLOCK: usize = 4;
/// Relative difference of eigenvalues that count as the same.
const SAME: f64 = 1e-6;
/// Relative difference to the last eigenvalue from which one that is left out matters.
const CLOSE: f64 = 1e-2;
/// Largest number of basis vectors in addition to four per eigenvalue.
const EXTRA: usize = 120;
/// How far the shift is from the requested value, relative to the smallest ratio of
/// the diagonals. It avoids an equation that has no solution.
const OFFSET: f64 = 1e-8;

/// Number of vectors after which the search for buckling loads continues closer to the first
/// one, in addition to two for each.
const FIRST: usize = 40;

fn largest_basis(options: &EigenOptions) -> usize {
    4 * options.count + EXTRA
}

fn too_slow(options: &EigenOptions) -> Error {
    let count = largest_basis(options);
    Error::Eigenvalues(format!("no convergence with {count} vectors"))
}

/// The matrices `K` and `M`, and which unknowns are prescribed.
struct Pair {
    stiffness: CsrMatrix,
    mass: CsrMatrix,
    fixed: Vec<bool>,
}

enum Search {
    Done(Vec<Mode>),
    /// Too many vectors were needed. This is slightly below the first eigenvalue.
    Slow(f64),
}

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

/// Orthonormal vectors in the inner product of `M`, or of `K` if `M` is indefinite, with their
/// products with that matrix.
#[derive(Default)]
struct Basis {
    vectors: Vec<Vec<f64>>,
    products: Vec<Vec<f64>>,
}

impl Basis {
    /// Adds the part of a vector that is new, unless there is none.
    fn add(&mut self, mut vector: Vec<f64>, metric: &CsrMatrix) -> bool {
        let mut product = vec![0.0; vector.len()];
        metric.multiply(&vector, &mut product);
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
        metric.multiply(&vector, &mut product);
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
    /// there may be fewer than requested if the problem has fewer. They are found with a
    /// shifted block Lanczos method.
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
        let is_indefinite = options.is_indefinite;
        if free == 0 || !is_indefinite && ratio.is_infinite() {
            return Err(Error::Eigenvalues("no time derivative terms".to_owned()));
        }
        if is_indefinite {
            let pair = Pair {
                stiffness,
                mass,
                fixed,
            };
            return match self.search(&pair, 0.0, state, options)? {
                Search::Done(modes) => Ok(modes),
                // Close to the first eigenvalue, several that hardly differ are easier to tell
                // apart.
                Search::Slow(estimate) => match self.search(&pair, estimate, state, options)? {
                    Search::Done(modes) => Ok(modes),
                    Search::Slow(_) => Err(too_slow(options)),
                },
            };
        }
        let shift = options.near - OFFSET * ratio;
        let pair = Pair {
            stiffness,
            mass,
            fixed,
        };
        match self.search(&pair, shift, state, options)? {
            Search::Done(modes) => Ok(modes),
            Search::Slow(_) => Err(too_slow(options)),
        }
    }

    /// Looks for eigenvalues close to a shift.
    fn search(
        &self,
        pair: &Pair,
        shift: f64,
        state: &State,
        options: &EigenOptions,
    ) -> Result<Search, Error> {
        let Pair {
            stiffness,
            mass,
            fixed,
        } = pair;
        let is_indefinite = options.is_indefinite;
        let size = self.dof_count();
        let metric = if is_indefinite {
            let mut metric = stiffness.clone();
            eliminate(&mut metric, fixed);
            metric
        } else {
            mass.clone()
        };
        let mut matrix = stiffness.clone();
        for row in 0..size {
            let (_, masses) = mass.row(row);
            let (_, values) = matrix.row_mut(row);
            for (value, mass) in values.iter_mut().zip(masses) {
                *value -= shift * mass;
            }
        }
        eliminate(&mut matrix, fixed);
        let scale = self.scaling(&matrix);
        matrix.scale_symmetrically(&scale);
        let inverse = Inverse {
            factors: crate::solve::factors(&matrix, &Analysis::new(&matrix, None))?,
            matrix,
            scale,
        };

        let mut basis = Basis::default();
        // Start from arbitrary vectors that contain all modes.
        let mut seed = 1_u64;
        let mut add_arbitrary = |basis: &mut Basis| -> Result<bool, Error> {
            let mut has_new = false;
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
                has_new |= basis.add(inverse.solve(&product)?, &metric);
            }
            Ok(has_new)
        };
        add_arbitrary(&mut basis)?;
        // The eigenvalues that were known when arbitrary vectors were added again.
        let mut before: Option<Vec<f64>> = None;
        let mut limit = if is_indefinite && shift == 0.0 {
            2 * options.count + FIRST
        } else {
            largest_basis(options)
        };
        // Images of the basis vectors, and the operator in the basis.
        let mut images: Vec<Vec<f64>> = Vec::new();
        let mut projected: Vec<Vec<f64>> = Vec::new();
        // With the metric `K`, the products with `M` have to be computed.
        let times_mass = |basis: &Basis, index: usize| {
            if !is_indefinite {
                return basis.products[index].clone();
            }
            let mut product = vec![0.0; size];
            mass.multiply(&basis.vectors[index], &mut product);
            product
        };
        loop {
            let added = images.len()..basis.vectors.len();
            for index in added.clone() {
                images.push(inverse.solve(&times_mass(&basis, index))?);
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
                        return Err(Error::Eigenvalues("equations not symmetric".to_owned()));
                    }
                    projected[i][j] = (forward + backward) / 2.0;
                    projected[j][i] = projected[i][j];
                }
            }
            for index in added.clone() {
                basis.add(images[index].clone(), &metric);
            }
            let is_complete = basis.vectors.len() == images.len();
            if !is_complete && images.len() < 2 * options.count + BLOCK {
                continue;
            }

            // The largest eigenvalues of the inverse are the closest to the shift.
            let (values, vectors) = symmetric_eigen(&projected);
            let mut order: Vec<usize> = (0..values.len()).collect();
            let eigenvalue = |i: usize| shift + values[i].recip();
            order.sort_by(|&i, &j| values[j].abs().total_cmp(&values[i].abs()));
            let largest = order.first().map_or(0.0, |&i| values[i].abs());
            if is_indefinite {
                order.retain(|&i| values[i].abs() > 1e-9 * largest && eigenvalue(i) > 0.0);
                order.sort_by(|&i, &j| eigenvalue(i).total_cmp(&eigenvalue(j)));
            }
            // Values that vanish belong to unknowns without mass.
            order.retain(|&i| values[i].abs() > 1e-12 * largest);
            let others = order.split_off(options.count.min(order.len()));
            // The error of a vector is the part of its image outside of the basis before the
            // last block was added. All images but the last ones are inside.
            let known = images.len();
            let outside: Vec<Vec<f64>> = basis.products[known..]
                .iter()
                .map(|product| {
                    let images = images[added.clone()].iter();
                    images.map(|image| dot(product, image)).collect()
                })
                .collect();
            let error = |&i: &usize| {
                let factors = &vectors[i][added.clone()];
                let parts = outside.iter().map(|products| dot(products, factors));
                parts.map(|x| x * x).sum::<f64>().sqrt() / values[i].abs()
            };
            // Others may only show up later if those of the opposite sign are closer.
            let is_missing = is_indefinite && order.len() < options.count;
            let is_accurate =
                !is_missing && order.iter().map(error).all(|e| e <= options.tolerance);
            if is_complete || is_accurate {
                // Vectors that are found from the first ones contain at most as many of the
                // same eigenvalue. Further copies of it can only come from others.
                let found: Vec<f64> = order.iter().map(|&i| values[i]).collect();
                let is_same = before.as_ref().is_some_and(|before| {
                    let mut pairs = before.iter().zip(&found);
                    before.len() == found.len()
                        && pairs.all(|(a, b)| (a - b).abs() <= SAME * b.abs())
                });
                if !is_same {
                    before = Some(found);
                    if add_arbitrary(&mut basis)? {
                        limit = images.len() + largest_basis(options);
                        continue;
                    }
                } else if !is_complete {
                    // An eigenvalue differs from its estimate by at most the error.
                    let last = order.last().map_or(0.0, |&i| values[i].abs());
                    let reaches = |i: &usize| {
                        let is_opposite = is_indefinite && values[*i] < 0.0;
                        !is_opposite && values[*i].abs() * (1.0 + error(i)) > (1.0 + CLOSE) * last
                    };
                    if others.iter().any(reaches) && images.len() <= limit {
                        continue;
                    }
                }
                let mut modes: Vec<Mode> = order
                    .iter()
                    .map(|&i| Mode {
                        eigenvalue: eigenvalue(i),
                        state: State {
                            values: normalized(basis.combine(&vectors[i])),
                            rates: vec![0.0; size],
                            time: state.time,
                            time_step: state.time_step,
                            is_approaching: false,
                            angular_frequency: 0.0,
                        },
                    })
                    .collect();
                modes.sort_by(|a, b| a.eigenvalue.total_cmp(&b.eigenvalue));
                return Ok(Search::Done(modes));
            }
            if images.len() > limit {
                // Estimates are never below the first eigenvalue. If one is below the shift
                // after all, it is found as well.
                let first = order.first();
                let first =
                    first.map(|i| eigenvalue(*i) * (1.0 - (2.0 * error(i)).clamp(0.02, 0.5)));
                return first.map(Search::Slow).ok_or_else(|| too_slow(options));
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
        system.fit(self, &state);
        let assemble = |factor: f64| {
            let mut matrix = CsrMatrix::clone(&system.matrix);
            let factors = vec![factor; self.fields.len()];
            self.assemble(&system.kernels, &state, &factors, Some(&mut matrix));
            matrix
        };
        let stiffness = assemble(0.0);
        // The rates enter linearly, so any factor will do. This one makes both
        // parts similar in size, which keeps the difference accurate.
        let unit = assemble(1.0);
        for matrix in [&stiffness, &unit] {
            self.check_defined(0, |row| {
                matrix.row(row).1.iter().all(|value| value.is_finite())
            })?;
        }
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
