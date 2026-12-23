//! Finite element discretization of systems given in weak form.
//!
//! A [`Problem`] holds a mesh, any number of fields and the terms of their weak
//! form. All fields are solved together, with a Jacobian derived automatically
//! from the terms, so couplings are always treated exactly.

mod basis;
mod coarse;
mod error;
mod output;
mod problem;
mod quadrature;
mod solve;

pub use basis::Order;
pub use error::Error;
pub use output::{Output, write_mesh_vtu, write_vtu};
pub use problem::{Field, Problem, Region, State};
pub use solve::{SolveOptions, SolveReport};
