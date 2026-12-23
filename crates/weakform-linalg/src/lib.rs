//! Sparse matrices and linear solvers.

mod csr;
mod dense;
mod direct;
mod gmres;
mod ilu;
mod ordering;
mod schwarz;
mod symmetric;
mod two_level;

pub use csr::{CsrMatrix, RowBlock};
pub use dense::thread_count;
pub use direct::{Analysis, SparseLu};
pub use gmres::{GmresOptions, GmresOutcome, gmres};
pub use ilu::{Ilu0, ZeroPivot};
pub use schwarz::Schwarz;
pub use symmetric::symmetric_eigen;
pub use two_level::{Aggregate, TwoLevel};

/// An approximate inverse of a matrix.
pub trait Preconditioner {
    /// Replaces `x` by the approximate solution of `A y = x`.
    fn apply(&self, x: &mut [f64]);
}

pub fn dot(a: &[f64], b: &[f64]) -> f64 {
    // Several sums at once can use vector instructions.
    const LANES: usize = 8;
    let ((a_chunks, a_rest), (b_chunks, b_rest)) = (a.as_chunks::<LANES>(), b.as_chunks::<LANES>());
    let rest = a_rest.iter().zip(b_rest);
    let rest: f64 = rest.map(|(a, b)| a * b).sum();
    let mut sums = [0.0; LANES];
    for (a, b) in a_chunks.iter().zip(b_chunks) {
        for (sum, (a, b)) in sums.iter_mut().zip(a.iter().zip(b)) {
            *sum += a * b;
        }
    }
    sums.iter().sum::<f64>() + rest
}

pub fn norm(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}
