//! Physics expressed as contributions to the weak form of a problem.
//!
//! Material properties and loads are arbitrary expressions. They may depend on
//! coordinates and on any field, which is how different physics are coupled.

mod elasticity;
mod heat;

pub use elasticity::{
    Elasticity, Stress, add_body_force, add_elasticity, add_traction, thermal_strain, von_mises,
};
pub use heat::{add_convection, add_heat_conduction, add_heat_flux, add_heat_source};
