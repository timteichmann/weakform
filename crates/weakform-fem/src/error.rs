use weakform_linalg::ZeroPivot;

#[derive(Debug)]
pub enum Error {
    /// The boundary normal was used in a term over the volume.
    NormalInVolume,
    /// A Dirichlet value or a source depends on something undefined in its context.
    InvalidSymbol(String),
    /// The linear system could not be factorized, often because constraints are missing.
    Factorization(ZeroPivot),
    /// The nonlinear iteration did not reach its tolerance.
    NotConverged {
        iterations: usize,
        /// Name of the worst field and its relative residual.
        field: String,
        residual: f64,
    },
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Error::NormalInVolume => {
                write!(f, "the boundary normal is not defined inside the volume")
            }
            Error::InvalidSymbol(message) => write!(f, "{message}"),
            Error::Factorization(pivot) => write!(
                f,
                "the linear system could not be factorized ({pivot}); \
                 check that every field is sufficiently constrained"
            ),
            Error::NotConverged {
                iterations,
                field,
                residual,
            } => write!(
                f,
                "no convergence after {iterations} iterations: \
                 field \"{field}\" has a relative residual of {residual:.2e}"
            ),
        }
    }
}

impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Error::Factorization(pivot) => Some(pivot),
            _ => None,
        }
    }
}
