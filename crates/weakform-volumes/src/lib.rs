//! Finite volumes on polyhedra, for gases with strong shocks.
//!
//! This is a prototype that model files cannot use yet. A gas has a mesh of its own, and
//! [`Overlap`] exchanges quantities with the mesh of other physics without losing any.

mod gas;
mod overlap;
mod polyhedra;

pub use gas::{Beyond, GasError, GasState, IdealGas, VolumeGas};
pub use overlap::Overlap;
pub use polyhedra::{Face, Polyhedra};
