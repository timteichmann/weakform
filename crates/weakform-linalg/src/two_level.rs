use crate::{CsrMatrix, Preconditioner, dot, norm};

/// A group of unknowns and the smooth error shapes to be removed on it.
pub struct Aggregate {
    pub dofs: Vec<usize>,
    /// Each mode has one value per entry of `dofs`.
    pub modes: Vec<Vec<f64>>,
}

/// Combines a preconditioner with an exact solution on a coarse space.
///
/// Most preconditioners remove local errors quickly but hardly affect
/// smooth ones that span the whole domain. Those are nearly combinations of the
/// modes of the aggregates, for which the system is solved directly.
pub struct TwoLevel<'a> {
    matrix: &'a CsrMatrix,
    smoother: Box<dyn Preconditioner>,
    aggregates: Vec<Aggregate>,
    /// Index of the first mode of each aggregate.
    offsets: Vec<usize>,
    coarse: DenseLu,
}

impl<'a> TwoLevel<'a> {
    /// Every unknown may be part of at most one aggregate.
    pub fn new(
        matrix: &'a CsrMatrix,
        smoother: Box<dyn Preconditioner>,
        mut aggregates: Vec<Aggregate>,
    ) -> Self {
        let mut offsets = Vec::with_capacity(aggregates.len());
        let mut size = 0;
        // Aggregate and position within it of each unknown.
        let mut locations = vec![None; matrix.size()];
        for (index, aggregate) in aggregates.iter_mut().enumerate() {
            orthonormalize(&mut aggregate.modes);
            offsets.push(size);
            size += aggregate.modes.len();
            for (position, &dof) in aggregate.dofs.iter().enumerate() {
                let previous = locations[dof].replace((index, position));
                assert!(previous.is_none(), "unknown {dof} is in two aggregates");
            }
        }
        let mut coarse = vec![0.0; size * size];
        for (row, &location) in locations.iter().enumerate() {
            let Some((row_aggregate, i)) = location else {
                continue;
            };
            let (columns, values) = matrix.row(row);
            for (&column, value) in columns.iter().zip(values) {
                let Some((column_aggregate, j)) = locations[column as usize] else {
                    continue;
                };
                for (m, row_mode) in aggregates[row_aggregate].modes.iter().enumerate() {
                    let factor = row_mode[i] * value;
                    let start = (offsets[row_aggregate] + m) * size + offsets[column_aggregate];
                    let modes = &aggregates[column_aggregate].modes;
                    for (entry, mode) in coarse[start..].iter_mut().zip(modes) {
                        *entry += factor * mode[j];
                    }
                }
            }
        }
        TwoLevel {
            matrix,
            smoother,
            aggregates,
            offsets,
            coarse: DenseLu::new(coarse, size),
        }
    }
}

impl Preconditioner for TwoLevel<'_> {
    fn apply(&self, x: &mut [f64]) {
        let mut coarse = Vec::with_capacity(self.coarse.size);
        for aggregate in &self.aggregates {
            for mode in &aggregate.modes {
                coarse.push(
                    aggregate
                        .dofs
                        .iter()
                        .zip(mode)
                        .map(|(&d, m)| x[d] * m)
                        .sum(),
                );
            }
        }
        self.coarse.solve(&mut coarse);
        let mut correction = vec![0.0; x.len()];
        for (aggregate, &offset) in self.aggregates.iter().zip(&self.offsets) {
            for (mode, coefficient) in aggregate.modes.iter().zip(&coarse[offset..]) {
                for (&dof, m) in aggregate.dofs.iter().zip(mode) {
                    correction[dof] += coefficient * m;
                }
            }
        }
        let mut product = vec![0.0; x.len()];
        self.matrix.multiply(&correction, &mut product);
        for (x, p) in x.iter_mut().zip(&product) {
            *x -= p;
        }
        self.smoother.apply(x);
        for (x, c) in x.iter_mut().zip(&correction) {
            *x += c;
        }
    }
}

/// Makes the vectors orthonormal and drops those that depend on earlier ones.
fn orthonormalize(vectors: &mut Vec<Vec<f64>>) {
    let mut result: Vec<Vec<f64>> = Vec::with_capacity(vectors.len());
    for mut vector in vectors.drain(..) {
        let original = norm(&vector);
        // The second pass removes the rounding errors of the first.
        for _ in 0..2 {
            for other in &result {
                let projection = dot(&vector, other);
                for (v, o) in vector.iter_mut().zip(other) {
                    *v -= projection * o;
                }
            }
        }
        let length = norm(&vector);
        if length > 1e-8 * original {
            vector.iter_mut().for_each(|v| *v /= length);
            result.push(vector);
        }
    }
    *vectors = result;
}

/// LU factorization of a dense matrix with row exchanges.
struct DenseLu {
    size: usize,
    factors: Vec<f64>,
    exchanges: Vec<usize>,
}

impl DenseLu {
    fn new(mut factors: Vec<f64>, size: usize) -> Self {
        let largest = factors.iter().fold(0.0, |a: f64, b| a.max(b.abs()));
        let mut exchanges = Vec::with_capacity(size);
        for k in 0..size {
            let pivot = (k..size)
                .max_by(|&a, &b| {
                    let size_of = |row: usize| factors[row * size + k].abs();
                    size_of(a).total_cmp(&size_of(b))
                })
                .expect("the range is not empty");
            exchanges.push(pivot);
            let (upper, lower) = factors.split_at_mut((k + 1) * size);
            let pivot_row = &mut upper[k * size..];
            if pivot != k {
                pivot_row.swap_with_slice(&mut lower[(pivot - k - 1) * size..][..size]);
            }
            if pivot_row[k].abs() <= 1e-14 * largest {
                // Only a preconditioner is needed, so a singular direction is left out.
                pivot_row[k] = f64::INFINITY;
            }
            for row in lower.chunks_exact_mut(size) {
                let factor = row[k] / pivot_row[k];
                row[k] = factor;
                if factor != 0.0 {
                    for (r, p) in row[k + 1..].iter_mut().zip(&pivot_row[k + 1..]) {
                        *r -= factor * p;
                    }
                }
            }
        }
        DenseLu {
            size,
            factors,
            exchanges,
        }
    }

    fn solve(&self, x: &mut [f64]) {
        for (k, &pivot) in self.exchanges.iter().enumerate() {
            x.swap(k, pivot);
        }
        for i in 0..self.size {
            let row = &self.factors[i * self.size..][..self.size];
            x[i] -= dot(&row[..i], &x[..i]);
        }
        for i in (0..self.size).rev() {
            let row = &self.factors[i * self.size..][..self.size];
            x[i] = (x[i] - dot(&row[i + 1..], &x[i + 1..])) / row[i];
        }
    }
}
