//! Sparse matrices and linear solvers.

mod block_ilu;
mod blocks;
mod border;
mod complex;
mod condensation;
mod csr;
mod dense;
mod direct;
mod gmres;
mod ilu;
mod memory;
mod multigrid;
mod nested;
mod ordering;
mod overlay;
mod schwarz;
mod separator;
mod sweep;
mod symmetric;
mod timing;
mod two_level;

pub use block_ilu::BlockIlu0;
pub use border::Border;
pub use complex::{ComplexElimination, complex_symmetric_elimination};
pub use condensation::{Condensation, Condensed, invert};
pub use csr::{CsrMatrix, RowBlock};
pub use dense::{schur_complement, symmetric_elimination, symmetric_schur_complement};
pub use direct::{Analysis, SparseLu};
pub use gmres::{GmresOptions, GmresOutcome, gmres};
pub use ilu::{Ilu0, ZeroPivot};
pub use memory::available_memory;
pub use multigrid::{Multigrid, MultigridOptions, Nodes};
pub use nested::{Inner, Interpolation, Nested};
pub use overlay::Overlay;
pub use schwarz::Schwarz;
pub use sweep::Sweep;
pub use symmetric::symmetric_eigen;
pub use timing::{Phase, phase_times, timed};
pub use two_level::{Aggregate, TwoLevel};
pub use weakform_kernels::{dot, for_each_chunk, thread_count};

/// A linear map from vectors to vectors of the same size, such as a matrix.
pub trait Operator {
    fn size(&self) -> usize;
    fn multiply(&self, x: &[f64], result: &mut [f64]);
}

impl Operator for CsrMatrix {
    fn size(&self) -> usize {
        self.size()
    }

    fn multiply(&self, x: &[f64], result: &mut [f64]) {
        self.multiply(x, result);
    }
}

/// An approximate inverse of a matrix.
pub trait Preconditioner: Send + Sync {
    /// Replaces `x` by the approximate solution of `A y = x`.
    fn apply(&self, x: &mut [f64]);

    /// Whether the result is not a linear function of `x`.
    fn is_variable(&self) -> bool {
        false
    }

    /// Factors for the residual of each equation that make them comparable, if there are
    /// better ones than the same for all.
    fn weights(&self) -> Option<&[f64]> {
        None
    }
}

pub fn norm(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}
