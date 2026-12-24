use weakform_linalg::ZeroPivot;

#[derive(Debug)]
pub enum Error {
    /// An expression depends on something undefined where it is evaluated.
    InvalidSymbol(String),
    /// The linear system could not be factorized, often because constraints are missing.
    Factorization(ZeroPivot),
    /// The linear system has no solution, often because constraints are missing.
    Singular,
    /// The nonlinear iteration did not reach its tolerance.
    NotConverged {
        iterations: usize,
        /// Name of the worst field and its relative residual, which is not finite if the
        /// equations have no value for some state.
        field: String,
        residual: f64,
    },
    /// The time step became too small to continue.
    StepTooSmall { time: f64 },
    /// The equations depend on the solution where only linear ones are possible.
    NotLinear,
    /// The equations are not polynomials of the imaginary unit.
    ImaginaryUnit,
    /// Distant sources have no value for the current shape, for the given reason.
    Exchange(String),
    /// Another thread asked for the end of the solution.
    Stopped,
    /// Eigenvalues cannot be computed for the given reason.
    Eigenvalues(String),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        const HINT: &str = "check that every field is sufficiently constrained";
        match self {
            Error::InvalidSymbol(message) | Error::Exchange(message) => write!(f, "{message}"),
            Error::Factorization(pivot) => {
                write!(
                    f,
                    "the linear system could not be factorized ({pivot}); {HINT}"
                )
            }
            Error::Eigenvalues(message) => write!(f, "eigenvalues cannot be found: {message}"),
            Error::Stopped => write!(f, "stopped"),
            Error::NotLinear => write!(
                f,
                "oscillations need linear equations, but these depend on the solution"
            ),
            Error::ImaginaryUnit => write!(
                f,
                "the imaginary unit may only be multiplied, up to its third power"
            ),
            Error::Singular => write!(f, "the linear system has no solution; {HINT}"),
            Error::NotConverged {
                field, residual, ..
            } if !residual.is_finite() && !field.is_empty() => write!(
                f,
                "the equations of the field \"{field}\" have no finite value; check formulas for \
                 divisions by zero, roots at zero and the like"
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
            Error::StepTooSmall { time } => {
                write!(f, "the time step became too small at time {time}")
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
