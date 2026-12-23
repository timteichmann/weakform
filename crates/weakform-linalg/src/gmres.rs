use std::thread;

use crate::{CsrMatrix, Preconditioner, dot, norm, thread_count};

/// Fewer values than this are handled by a single thread.
const PARALLEL_VALUES: usize = 500_000;
/// Length of vectors that are combined at a time.
const PIECE: usize = 1024;

#[derive(Clone, Copy, Debug)]
pub struct GmresOptions {
    /// Stop once the residual norm falls below this fraction of the right-hand side norm.
    pub tolerance: f64,
    pub max_iterations: usize,
    /// Number of basis vectors kept before restarting.
    pub restart: usize,
}

impl Default for GmresOptions {
    fn default() -> Self {
        GmresOptions {
            tolerance: 1e-10,
            max_iterations: 5000,
            restart: 150,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct GmresOutcome {
    pub iterations: usize,
    /// Norm of the true residual divided by the norm of the right-hand side.
    pub relative_residual: f64,
    pub converged: bool,
}

/// Solves `A x = b` with restarted, right-preconditioned GMRES, starting from `x`.
///
/// Right preconditioning makes the monitored residual that of the original system.
pub fn gmres(
    matrix: &CsrMatrix,
    preconditioner: &dyn Preconditioner,
    b: &[f64],
    x: &mut [f64],
    options: &GmresOptions,
) -> GmresOutcome {
    let size = matrix.size();
    let b_norm = norm(b);
    if b_norm == 0.0 {
        x.fill(0.0);
        return GmresOutcome {
            iterations: 0,
            relative_residual: 0.0,
            converged: true,
        };
    }
    let target = options.tolerance * b_norm;
    let restart = options.restart.max(1);
    let mut iterations = 0;
    let mut previous_residual = f64::INFINITY;
    let mut residual = vec![0.0; size];
    let mut scratch = vec![0.0; size];
    loop {
        matrix.multiply(x, &mut residual);
        for (r, b) in residual.iter_mut().zip(b) {
            *r = b - *r;
        }
        let residual_norm = norm(&residual);
        let converged = residual_norm <= target;
        // A cycle without real progress means that more of them will not help either.
        let stagnated = residual_norm.is_nan() || residual_norm > 0.999 * previous_residual;
        if converged || stagnated || iterations >= options.max_iterations {
            return GmresOutcome {
                iterations,
                relative_residual: residual_norm / b_norm,
                converged,
            };
        }
        previous_residual = residual_norm;

        let mut basis = vec![
            residual
                .iter()
                .map(|r| r / residual_norm)
                .collect::<Vec<_>>(),
        ];
        // Columns of the triangular factor of the Hessenberg matrix.
        let mut triangular: Vec<Vec<f64>> = Vec::new();
        let mut rotations: Vec<(f64, f64)> = Vec::new();
        let mut rhs = vec![residual_norm];
        while triangular.len() < restart && iterations < options.max_iterations {
            iterations += 1;
            scratch.copy_from_slice(&basis[triangular.len()]);
            preconditioner.apply(&mut scratch);
            let mut next = vec![0.0; size];
            matrix.multiply(&scratch, &mut next);
            let mut column = remove_projections(&mut next, &basis);
            let next_norm = norm(&next);
            for (row, &(c, s)) in rotations.iter().enumerate() {
                let (upper, lower) = (column[row], column[row + 1]);
                column[row] = c * upper + s * lower;
                column[row + 1] = c * lower - s * upper;
            }
            let last = column.len() - 1;
            let length = column[last].hypot(next_norm);
            if length == 0.0 || !length.is_finite() {
                break;
            }
            let (c, s) = (column[last] / length, next_norm / length);
            column[last] = length;
            rotations.push((c, s));
            triangular.push(column);
            rhs.push(-s * rhs[last]);
            rhs[last] *= c;
            if rhs[last + 1].abs() <= target || next_norm == 0.0 {
                break;
            }
            next.iter_mut().for_each(|n| *n /= next_norm);
            basis.push(next);
        }

        let count = triangular.len();
        let mut coefficients = rhs[..count].to_vec();
        for row in (0..count).rev() {
            for column in row + 1..count {
                coefficients[row] -= triangular[column][row] * coefficients[column];
            }
            coefficients[row] /= triangular[row][row];
        }
        scratch.fill(0.0);
        for (coefficient, vector) in coefficients.iter().zip(&basis) {
            for (s, v) in scratch.iter_mut().zip(vector) {
                *s += coefficient * v;
            }
        }
        preconditioner.apply(&mut scratch);
        for (x, s) in x.iter_mut().zip(&scratch) {
            *x += s;
        }
    }
}

/// Makes a vector orthogonal to an orthonormal basis and returns the projections.
fn remove_projections(vector: &mut [f64], basis: &[Vec<f64>]) -> Vec<f64> {
    let mut sums = vec![0.0; basis.len()];
    let threads = match vector.len() * basis.len() {
        PARALLEL_VALUES.. => thread_count(),
        _ => 1,
    };
    let length = vector.len().div_ceil(threads);
    // The second pass removes the rounding errors of the first.
    for _ in 0..2 {
        let project = |first: usize, part: &[f64]| -> Vec<f64> {
            let mut sums = vec![0.0; basis.len()];
            // Short pieces stay in the cache for all vectors of the basis.
            for (index, piece) in part.chunks(PIECE).enumerate() {
                let first = first + index * PIECE;
                for (sum, vector) in sums.iter_mut().zip(basis) {
                    *sum += dot(&vector[first..first + piece.len()], piece);
                }
            }
            sums
        };
        let mut projections = vec![0.0; basis.len()];
        thread::scope(|scope| {
            let mut parts = vector.chunks(length).enumerate();
            let own = parts.next();
            let others: Vec<_> = parts
                .map(|(index, part)| scope.spawn(move || project(index * length, part)))
                .collect();
            let results = own.map(|(_, part)| project(0, part)).into_iter();
            let others = others
                .into_iter()
                .map(|handle| handle.join().expect("projections do not panic"));
            for result in results.chain(others) {
                for (sum, value) in projections.iter_mut().zip(result) {
                    *sum += value;
                }
            }
        });
        let subtract = |first: usize, part: &mut [f64]| {
            for (index, piece) in part.chunks_mut(PIECE).enumerate() {
                let first = first + index * PIECE;
                for (vector, projection) in basis.iter().zip(&projections) {
                    let values = &vector[first..first + piece.len()];
                    for (x, v) in piece.iter_mut().zip(values) {
                        *x -= projection * v;
                    }
                }
            }
        };
        thread::scope(|scope| {
            let mut parts = vector.chunks_mut(length).enumerate();
            let own = parts.next();
            for (index, part) in parts {
                let subtract = &subtract;
                scope.spawn(move || subtract(index * length, part));
            }
            if let Some((_, part)) = own {
                subtract(0, part);
            }
        });
        for (sum, projection) in sums.iter_mut().zip(projections) {
            *sum += projection;
        }
    }
    sums
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Aggregate, Ilu0, TwoLevel, ZeroPivot};

    /// Upwinded convection-diffusion on a square grid: nonsymmetric and sparse.
    fn convection_diffusion(n: usize) -> CsrMatrix {
        let mut starts = vec![0];
        let mut columns = Vec::new();
        let mut values = Vec::new();
        for i in 0..n * n {
            let (row, column) = (i / n, i % n);
            let mut push = |inside: bool, j: usize, value: f64| {
                if inside {
                    columns.push(j as u32);
                    values.push(value);
                }
            };
            push(row > 0, i.wrapping_sub(n), -1.0);
            push(column > 0, i.wrapping_sub(1), -1.7);
            push(true, i, 4.7);
            push(column + 1 < n, i + 1, -1.0);
            push(row + 1 < n, i + n, -1.0);
            starts.push(columns.len());
        }
        let mut matrix = CsrMatrix::from_pattern(starts, columns);
        matrix.values_mut().copy_from_slice(&values);
        matrix
    }

    #[test]
    fn solves_nonsymmetric_system() {
        for restart in [10, 200] {
            let matrix = convection_diffusion(20);
            let exact: Vec<f64> = (0..400).map(|i| (i as f64 * 0.37).sin()).collect();
            let mut b = vec![0.0; 400];
            matrix.multiply(&exact, &mut b);
            let mut x = vec![0.0; 400];
            let options = GmresOptions {
                restart,
                tolerance: 1e-12,
                ..Default::default()
            };
            let outcome = gmres(&matrix, &Ilu0::new(&matrix).unwrap(), &b, &mut x, &options);
            assert!(outcome.converged, "{outcome:?}");
            let error: Vec<f64> = x.iter().zip(&exact).map(|(a, b)| a - b).collect();
            assert!(norm(&error) < 1e-9);
        }
    }

    #[test]
    fn coarse_correction_saves_iterations() {
        let (n, blocks) = (60, 6);
        let matrix = convection_diffusion(n);
        let aggregates = (0..blocks * blocks)
            .map(|block| {
                let dofs: Vec<usize> = (0..n * n)
                    .filter(|i| i / n * blocks / n * blocks + i % n * blocks / n == block)
                    .collect();
                // The repeated mode must be recognized as redundant.
                let ones = vec![1.0; dofs.len()];
                Aggregate {
                    dofs,
                    modes: vec![ones.clone(), ones],
                }
            })
            .collect();
        let exact: Vec<f64> = (0..n * n).map(|i| 1.0 + (i as f64 * 0.37).sin()).collect();
        let mut b = vec![0.0; n * n];
        matrix.multiply(&exact, &mut b);
        let ilu = Ilu0::new(&matrix).unwrap();
        let mut x = vec![0.0; n * n];
        let single = gmres(&matrix, &ilu, &b, &mut x, &GmresOptions::default());
        let two_level = TwoLevel::new(&matrix, Box::new(ilu), aggregates);
        x.fill(0.0);
        let double = gmres(&matrix, &two_level, &b, &mut x, &GmresOptions::default());
        assert!(single.converged && double.converged);
        assert!(
            double.iterations < single.iterations,
            "{double:?} {single:?}"
        );
        assert!(x.iter().zip(&exact).all(|(a, b)| (a - b).abs() < 1e-7));
    }

    #[test]
    fn ilu_is_exact_without_fill_in() {
        // A tridiagonal matrix has no fill-in, so the factorization is a direct solver.
        let n = 30;
        let mut starts = vec![0];
        let mut columns = Vec::new();
        for i in 0..n {
            columns.extend((i.max(1) - 1..(i + 2).min(n)).map(|j| j as u32));
            starts.push(columns.len());
        }
        let mut matrix = CsrMatrix::from_pattern(starts, columns);
        for i in 0..n {
            matrix.add(i, i, 3.0);
            if i > 0 {
                matrix.add(i, i - 1, -1.5);
                matrix.add(i - 1, i, -1.0);
            }
        }
        let exact: Vec<f64> = (0..n).map(|i| i as f64).collect();
        let mut x = vec![0.0; n];
        matrix.multiply(&exact, &mut x);
        Ilu0::new(&matrix).unwrap().apply(&mut x);
        assert!(x.iter().zip(&exact).all(|(a, b)| (a - b).abs() < 1e-4));
    }

    #[test]
    fn singular_matrix_is_reported() {
        let mut matrix = CsrMatrix::from_pattern(vec![0, 2, 4], vec![0, 1, 0, 1]);
        for (row, column) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
            matrix.add(row, column, 1.0);
        }
        assert!(matches!(Ilu0::new(&matrix), Err(ZeroPivot { .. })));
    }
}
