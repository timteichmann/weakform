//! Physics expressed as contributions to the weak form of a problem.
//!
//! Material properties and loads are arbitrary expressions. They may depend on
//! coordinates and on any field, which is how different physics are coupled.
//! All functions work in one, two and three dimensions and with axial symmetry
//! unless they state otherwise.

mod elasticity;
mod heat;
mod operators;

pub use elasticity::{
    Elasticity, OutOfPlane, add_elasticity, add_force, add_inertia, thermal_strain, von_mises,
};
pub use heat::{
    STEFAN_BOLTZMANN, add_convection, add_heat_conduction, add_heat_source, add_heat_storage,
    add_radiation,
};
pub use operators::{Tensor, add_flux, add_tensor_flux, divergence, gradient, trace};
