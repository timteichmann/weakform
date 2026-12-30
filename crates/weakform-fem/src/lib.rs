//! Discretization of systems given in weak form with finite elements and control volumes.
//!
//! A [`Problem`] holds a mesh, any number of fields and the terms of their weak
//! form. All fields are solved together, with a Jacobian derived automatically
//! from the terms, so couplings are always treated exactly.

mod adapt;
mod adjoint;
mod assembly;
mod basis;
mod batch;
mod blockage;
mod coarse;
mod control;
mod cycles;
mod distant;
mod division;
mod edges;
mod eigen;
mod error;
mod exterior;
mod harmonic;
mod local;
mod meeting;
mod moved;
mod output;
mod overlap;
mod passage;
mod path;
mod problem;
mod quadrature;
mod refine;
mod samples;
mod signals;
mod solve;
mod stages;
mod tangential;
pub mod tracks;
mod transient;
mod turning;
mod volume;

pub use adapt::Adaptation;
pub use adjoint::{Goal, Influence};
pub use basis::Element;
pub use cycles::{CycleOptions, CycleReport};
pub use distant::{DistantSource, Exchange, Movement, Views};
pub use eigen::{EigenOptions, Mode};
pub use error::Error;
pub use exterior::{Exterior, Horizon, Mirror, OuterWaves, outer_slope, outer_slopes};
pub use harmonic::{Amplitude, Oscillation, disturbance, imaginary_unit};
pub use output::{Output, write_mesh_vtu, write_vtu};
pub use passage::Passage;
pub use path::load_share;
pub use problem::{
    Coordinates, Field, Followers, Problem, Region, State, cell_axis, cell_bend, cell_metric,
    cell_size, corner_slope, edge_conductance, offset, surface_size,
};
pub use quadrature::gauss_points;
pub use refine::{ErrorEstimate, Measure};
pub use solve::{LinearSolver, Mixing, SolveOptions, SolveReport};
pub use transient::{
    Decision, Evolution, TransientOptions, TransientReport, approaching, delayed, time, time_step,
};
pub use turning::{Track, Turn};
pub use weakform_mesh::{BoundaryId, DomainId};
