//! Solutions on a coarser space of functions as part of a preconditioner.

use std::sync::Arc;

use weakform_kernels::{add_scaled, map, thread_count};

use crate::{CsrMatrix, GmresOptions, Preconditioner, dot, gmres};

/// Describes functions of a coarser space by the unknowns of a finer one.
pub struct Interpolation {
    /// Number of coarse unknowns.
    width: usize,
    starts: Vec<usize>,
    columns: Vec<u32>,
    values: Vec<f64>,
}

impl Interpolation {
    /// Each row describes how a fine unknown follows from coarse ones.
    pub fn new(width: usize, rows: impl Iterator<Item = Vec<(usize, f64)>>) -> Self {
        let mut result = Interpolation {
            width,
            starts: vec![0],
            columns: Vec::new(),
            values: Vec::new(),
        };
        for row in rows {
            for (column, value) in row {
                assert!(column < width);
                result.columns.push(column as u32);
                result.values.push(value);
            }
            result.starts.push(result.columns.len());
        }
        result
    }

    pub fn width(&self) -> usize {
        self.width
    }

    /// The matrix between the functions of the coarse space.
    pub fn reduce(&self, matrix: &CsrMatrix) -> CsrMatrix {
        coarse_matrix(matrix, self, &self.transposed(), false)
    }

    fn height(&self) -> usize {
        self.starts.len() - 1
    }

    fn row(&self, row: usize) -> impl Iterator<Item = (usize, f64)> {
        let range = self.starts[row]..self.starts[row + 1];
        let columns = self.columns[range.clone()].iter();
        columns
            .map(|&column| column as usize)
            .zip(self.values[range].iter().copied())
    }

    fn transposed(&self) -> Interpolation {
        let mut starts = vec![0; self.width + 1];
        for &column in &self.columns {
            starts[column as usize + 1] += 1;
        }
        for i in 0..self.width {
            starts[i + 1] += starts[i];
        }
        let mut next = starts.clone();
        let mut columns = vec![0; self.columns.len()];
        let mut values = vec![0.0; self.columns.len()];
        for row in 0..self.height() {
            for (column, value) in self.row(row) {
                columns[next[column]] = row as u32;
                values[next[column]] = value;
                next[column] += 1;
            }
        }
        Interpolation {
            width: self.height(),
            starts,
            columns,
            values,
        }
    }

    fn multiply(&self, x: &[f64]) -> Vec<f64> {
        let tasks = 4 * thread_count();
        let size = self.height().div_ceil(tasks).max(1);
        let parts = map(self.height().div_ceil(size), |task| {
            let rows = task * size..((task + 1) * size).min(self.height());
            rows.map(|row| self.row(row).map(|(column, value)| value * x[column]).sum())
                .collect::<Vec<f64>>()
        });
        parts.concat()
    }
}

/// Combines a preconditioner for errors that change quickly with one on a coarser space
/// for all others.
pub struct Nested {
    matrix: Arc<CsrMatrix>,
    smoother: Box<dyn Preconditioner>,
    interpolation: Interpolation,
    restriction: Interpolation,
    coarse: Box<dyn Preconditioner>,
}

impl Nested {
    /// `coarse` creates the preconditioner for the matrix of the coarse space.
    ///
    /// Unknowns without a positive diagonal entry, such as a pressure that keeps a volume,
    /// need others that react to them. Those may be missing in the coarse space. So what
    /// they do in the fine one is added.
    pub fn new(
        matrix: Arc<CsrMatrix>,
        smoother: Box<dyn Preconditioner>,
        interpolation: Interpolation,
        coarse: impl FnOnce(CsrMatrix) -> Box<dyn Preconditioner>,
    ) -> Self {
        let restriction = interpolation.transposed();
        let coarse = coarse(coarse_matrix(&matrix, &interpolation, &restriction, true));
        Self::with_coarse(matrix, smoother, interpolation, coarse)
    }

    /// Like [`Nested::new`] with a known preconditioner for the coarse space, such as one for
    /// the matrix given by [`Interpolation::reduce`].
    pub fn with_coarse(
        matrix: Arc<CsrMatrix>,
        smoother: Box<dyn Preconditioner>,
        interpolation: Interpolation,
        coarse: Box<dyn Preconditioner>,
    ) -> Self {
        let restriction = interpolation.transposed();
        Nested {
            matrix,
            smoother,
            interpolation,
            restriction,
            coarse,
        }
    }
}

impl Preconditioner for Nested {
    fn apply(&self, x: &mut [f64]) {
        let mut residual = x.to_vec();
        let mut image = vec![0.0; x.len()];
        self.smoother.apply(x);
        self.matrix.multiply(x, &mut image);
        // Incomplete factors can overshoot a few errors by far. As much of this step as
        // leaves the least residual spoils little for the coarse space.
        let factor = dot(&image, &residual) / dot(&image, &image);
        let factor = if factor.is_finite() { factor } else { 1.0 };
        x.iter_mut().for_each(|value| *value *= factor);
        add_scaled(&mut residual, -factor, &image);
        let mut coarse = self.restriction.multiply(&residual);
        self.coarse.apply(&mut coarse);
        let correction = self.interpolation.multiply(&coarse);
        add_scaled(x, 1.0, &correction);
        self.matrix.multiply(&correction, &mut image);
        add_scaled(&mut residual, -1.0, &image);
        self.smoother.apply(&mut residual);
        add_scaled(x, 1.0, &residual);
    }

    fn is_variable(&self) -> bool {
        true
    }
}

/// Solves a system up to a moderate accuracy with another preconditioner.
pub struct Inner {
    matrix: Arc<CsrMatrix>,
    preconditioner: Box<dyn Preconditioner>,
    options: GmresOptions,
}

impl Inner {
    pub fn new(
        matrix: Arc<CsrMatrix>,
        preconditioner: Box<dyn Preconditioner>,
        options: GmresOptions,
    ) -> Self {
        Inner {
            matrix,
            preconditioner,
            options,
        }
    }
}

impl Preconditioner for Inner {
    fn apply(&self, x: &mut [f64]) {
        let b = x.to_vec();
        x.fill(0.0);
        gmres(
            self.matrix.as_ref(),
            self.preconditioner.as_ref(),
            &b,
            x,
            &self.options,
        );
    }

    fn is_variable(&self) -> bool {
        true
    }
}

/// The matrix between the functions of the coarse space, optionally with what is missing
/// there for unknowns without a positive diagonal entry.
fn coarse_matrix(
    matrix: &CsrMatrix,
    interpolation: &Interpolation,
    restriction: &Interpolation,
    adds_reactions: bool,
) -> CsrMatrix {
    let width = interpolation.width;
    let diagonal: Vec<f64> = map(matrix.size(), |row| matrix.get(row, row));
    // Fine unknowns that are coarse ones as well.
    let is_kept = |row: usize| {
        let mut entries = interpolation.row(row);
        entries.next().is_some() && entries.next().is_none()
    };
    // The coarse unknown for each fine one without a positive diagonal entry.
    let constraint = |row: usize| {
        let place = interpolation.row(row).next().map(|(column, _)| column);
        place.filter(|_| adds_reactions && diagonal[row] <= 0.0 && is_kept(row))
    };
    let tasks = 4 * thread_count();
    let size = width.div_ceil(tasks).max(1);
    let parts = map(width.div_ceil(size), |task| {
        let mut sums = vec![0.0; width];
        let mut is_used = vec![false; width];
        let mut used: Vec<u32> = Vec::new();
        let (mut counts, mut columns, mut values) = (Vec::new(), Vec::new(), Vec::new());
        for row in task * size..((task + 1) * size).min(width) {
            let mut add = |column: usize, value: f64| {
                if !is_used[column] {
                    is_used[column] = true;
                    used.push(column as u32);
                }
                sums[column] += value;
            };
            add(row, 0.0);
            for (fine, weight) in restriction.row(row) {
                let (entries, factors) = matrix.row(fine);
                for (&entry, &factor) in entries.iter().zip(factors) {
                    let entry = entry as usize;
                    if factor == 0.0 {
                        continue;
                    }
                    for (column, value) in interpolation.row(entry) {
                        add(column, weight * factor * value);
                    }
                    if constraint(fine) != Some(row) || is_kept(entry) || diagonal[entry] <= 0.0 {
                        continue;
                    }
                    let (others, reactions) = matrix.row(entry);
                    for (&other, reaction) in others.iter().zip(reactions) {
                        if let Some(column) = constraint(other as usize) {
                            add(column, -factor * reaction / diagonal[entry]);
                        }
                    }
                }
            }
            // Without a function there, the unknown has no equation.
            if used.iter().all(|&column| sums[column as usize] == 0.0) {
                sums[row] = 1.0;
            }
            used.sort_unstable();
            for &column in &used {
                let value = std::mem::take(&mut sums[column as usize]);
                is_used[column as usize] = false;
                if value != 0.0 || column as usize == row {
                    columns.push(column);
                    values.push(value);
                }
            }
            used.clear();
            counts.push(columns.len());
        }
        (counts, columns, values)
    });
    let mut starts = vec![0];
    let (mut columns, mut values) = (Vec::new(), Vec::new());
    for (counts, own_columns, own_values) in parts {
        let first = columns.len();
        starts.extend(counts.iter().map(|count| first + count));
        columns.extend(own_columns);
        values.extend(own_values);
    }
    let mut result = CsrMatrix::from_pattern(starts, columns);
    result.values_mut().copy_from_slice(&values);
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{SparseLu, direct::tests::darcy};

    #[test]
    fn a_coarse_space_with_all_functions_is_exact() {
        // The pressures have no diagonal entries, but nothing is missing that reacts.
        struct Nothing;
        impl Preconditioner for Nothing {
            fn apply(&self, x: &mut [f64]) {
                x.fill(0.0);
            }
        }
        let matrix = Arc::new(darcy(8));
        let size = matrix.size();
        let interpolation = Interpolation::new(size, (0..size).map(|i| vec![(i, 1.0)]));
        let accuracy = GmresOptions {
            tolerance: 1e-10,
            ..GmresOptions::default()
        };
        let nested = Nested::new(matrix.clone(), Box::new(Nothing), interpolation, |coarse| {
            let factors = Box::new(SparseLu::new(&coarse));
            Box::new(Inner::new(Arc::new(coarse), factors, accuracy))
        });
        let b: Vec<f64> = (0..size).map(|i| (i as f64 * 0.3).sin()).collect();
        let mut x = b.clone();
        nested.apply(&mut x);
        let mut image = vec![0.0; size];
        matrix.multiply(&x, &mut image);
        assert!(image.iter().zip(&b).all(|(a, b)| (a - b).abs() < 1e-8));
    }
}
