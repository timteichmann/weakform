use weakform_linalg::ZeroPivot;

#[derive(Debug)]
pub enum Error {
    /// An expression depends on something undefined where it is evaluated.
    InvalidSymbol(String),
    /// The linear system could not be factorized, often because constraints are missing.
    Factorization(ZeroPivot),
    /// The linear system has no solution, often because constraints are missing.
    Singular,
    /// Bodies that may touch others move far away, as nothing holds them.
    Unsupported,
    /// The nonlinear iteration did not reach its tolerance.
    NotConverged {
        iterations: usize,
        /// Name of the worst field and its relative residual, which is not finite if the
        /// equations have no value for some state.
        field: String,
        residual: f64,
    },
    /// Factors of the matrix need more memory in bytes than there is.
    Memory { needed: f64 },
    /// The time step became too small to continue.
    StepTooSmall { time: f64 },
    /// The equations depend on the solution where only linear ones are possible.
    NotLinear,
    /// A formula has no value for complex numbers.
    ImaginaryUnit,
    /// The derivatives of the equations are not known exactly.
    Linearization,
    /// Distant sources have no value for the current shape, for the given reason.
    Exchange(String),
    /// Another thread asked for the end of the solution.
    Stopped,
    /// Eigenvalues cannot be computed for the given reason.
    Eigenvalues(String),
}

impl Error {
    /// Iterations of a search that has failed, as far as they are known.
    pub(crate) fn iterations(&self) -> usize {
        match self {
            Error::NotConverged { iterations, .. } => *iterations,
            _ => 1,
        }
    }

    /// Whether a solution may still be found from another start or with shorter steps.
    pub fn is_failed_search(&self) -> bool {
        matches!(
            self,
            Error::NotConverged { .. } | Error::Singular | Error::Unsupported
        )
    }
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        const HINT: &str = "check boundary conditions for underconstrained fields";
        match self {
            Error::InvalidSymbol(message) | Error::Exchange(message) => write!(f, "{message}"),
            Error::Factorization(pivot) => {
                write!(f, "Singular matrix ({pivot}); {HINT}")
            }
            Error::Eigenvalues(message) => write!(f, "Eigenvalue solver failed: {message}"),
            Error::Stopped => write!(f, "Stopped"),
            Error::NotLinear => write!(f, "Linear equations required for frequency response"),
            Error::Linearization => write!(
                f,
                "Operating point: exact derivatives not available with control volumes; \"method = elements\" required"
            ),
            Error::ImaginaryUnit => write!(
                f,
                "Complex value not supported by max, min, sign, log, tables and fractional powers"
            ),
            Error::Memory { needed } => write!(
                f,
                "Insufficient memory: {:.1} GB required for factorization; use a coarser mesh or linear elements",
                needed / 1e9
            ),
            Error::Singular => write!(f, "Singular linear system; {HINT}"),
            Error::Unsupported => write!(
                f,
                "Body in contact without support in some direction; add friction, a symmetry condition or a support"
            ),
            Error::NotConverged {
                field, residual, ..
            } if !residual.is_finite() && !field.is_empty() => write!(
                f,
                "Residual of field \"{field}\" not finite; check expressions for division by zero or invalid arguments"
            ),
            Error::NotConverged {
                iterations,
                field,
                residual,
            } => write!(
                f,
                "No convergence after {iterations} iterations; relative residual of field \"{field}\": {residual:.2e}"
            ),
            Error::StepTooSmall { time } => {
                write!(f, "Minimum time step reached at t = {time} s")
            }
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
