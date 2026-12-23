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
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

pub fn norm(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}
