//! Physics expressed as contributions to the weak form of a problem.
//!
//! Material properties and loads are arbitrary expressions. They may depend on
//! coordinates and on any field, which is how different physics are coupled.
//! All functions work in one, two and three dimensions and with axial symmetry
//! unless they state otherwise.

mod anisotropic;
mod black;
mod buckling;
mod caloric;
mod compressible;
mod contact;
mod elasticity;
mod electric;
mod electrochemistry;
mod energy;
mod field_stress;
mod film;
mod flow;
mod frequency;
mod gas_turbulence;
mod heat;
mod inner;
mod large_strain;
mod magnetic;
mod mixture;
mod motion;
mod moving;
mod operators;
mod phase_field;
mod plasticity;
mod plate;
mod porous;
mod rubber;
mod semiconductor;
mod shell;
mod sound;
mod species;
mod stabilized;
mod turbulence;
mod turning;
mod view;
mod volumes;
mod waves;

pub use anisotropic::{Orthotropic, Piezoelectric, diagonal, turned};
pub use black::black_part;
pub use buckling::{add_buckling, linear_rate};
pub use caloric::{PureGas, StoredHeat};
pub use compressible::{
    Gas, GasOpening, GasRegions, MeshMotion, Pores, Seepage, WallExchange,
    add_compressible_boundary, add_compressible_flow, add_compressible_storage, add_gas_force,
    add_gas_opening, add_gas_seepage, add_gas_weight, add_no_slip_wall, add_shock_capturing,
    add_slip_friction, add_viscous_flow,
};
pub use contact::{
    Contact, Interface, add_contact_heating, add_exchange, add_layer_exchange, add_support,
    other_side,
};
pub use elasticity::{
    Elasticity, LinearLaw, OutOfPlane, add_damping, add_elasticity, add_force, add_inertia,
    add_mass, add_springs, add_viscous_stress, thermal_strain, von_mises,
};
pub use electric::{
    VACUUM_PERMITTIVITY, add_charge, add_electric_currents, add_electrostatics, electric_field,
    joule_heating, lorentz_force, motional_field,
};
pub use electrochemistry::{Electrolyte, Kinetics, Salt, Spheres};
pub use energy::{
    FreeEnergy, elastic_energy, magnetic_energy, missing_strain, symbols, total_rate,
};
pub use field_stress::{add_field_forces, add_outer_field_forces, field_stress};
pub use film::{Film, add_film_conduction, tangential};
pub use flow::{
    FlowMethod, Swirl, add_advection, add_incompressible_flow, add_momentum_storage, add_opening,
    add_transport_stabilization, flow_stress, material_rate,
};
pub use gas_turbulence::GasTurbulence;
pub use heat::{
    Melting, STEFAN_BOLTZMANN, WallHeat, add_convection, add_heat_conduction, add_heat_source,
    add_heat_storage, add_radiation,
};
pub use inner::{
    Polynomials, Shape, Weighted, directions, directions_around, directions_inside, range_points,
    reflectance,
};
pub use large_strain::Deformation;
pub use magnetic::{
    VACUUM_PERMEABILITY, add_current, add_eddy_currents, add_gauge, add_magnetic_field, curl,
    flux_density, gauge_element,
};
pub use mixture::{Substance, add_enthalpy_of_diffusion, add_gas_heating};
pub use motion::{Motion, rate_of};
pub use moving::{MovingDomains, MovingMesh, add_flat_surface, add_flow_contact};
pub use operators::{
    Tensor, add_flux, add_source, add_storage, add_tensor_flux, divergence, gradient, small_strain,
    trace,
};
pub use phase_field::{GrowingFlow, PhaseField};
pub use plasticity::{Plasticity, Relaxation, stress_without};
pub use plate::{Plate, PlateForces, PlateStiffness};
pub use porous::{add_consolidation, add_porous_flow, add_seepage_contact, seepage_velocity};
pub use rubber::{RubberEnergy, rubber_deviator};
pub use semiconductor::{
    ELEMENTARY_CHARGE, Potentials, Recombination, Semiconductor, add_dielectric, thermal_voltage,
};
pub use shell::{Shell, ShellForces, ShellStiffness};
pub use sound::{add_sound, add_sound_absorption, add_sound_contact, add_sound_source};
pub use species::{FARADAY, GAS_CONSTANT, diffusive_flux, migration_flux};
pub use stabilized::{LinearFlow, add_streamline_stabilization};
pub use turbulence::{StartingLayer, Transported, Turbulence, TurbulenceModel, TurbulentWall};
pub use turning::{Joint, add_joint};
pub use view::{
    Absorption, Image, Patch, Union, absorption, balance_views, filled_views, unite, view_areas,
};
pub use volumes::VolumeFlow;
pub use waves::{Memory, Pulse, Wave, absorbing_factors};
