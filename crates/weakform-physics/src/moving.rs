//! Flow in a region whose shape changes, and its contact with solids.

use weakform_fem::{Field, Problem, Region, cell_size};
use weakform_symbolic::{Expr, sum};

use crate::large_strain::Deformation;
use crate::operators::{Tensor, add_tensor_flux, gradient};

/// A mesh that moves with the boundary of a fluid, while the fluid moves through it.
///
/// All integrals are taken over the initial shape.
#[derive(Clone, Debug)]
pub struct MovingMesh {
    /// How far the points of the mesh have moved.
    pub displacement: Field,
    pub deformation: Deformation,
}

impl MovingMesh {
    /// Uses a vector field for the displacement of the mesh, which should have
    /// the same element as the velocity.
    pub fn new(problem: &Problem, displacement: Field) -> Self {
        MovingMesh {
            displacement,
            deformation: Deformation::new(problem, displacement),
        }
    }

    /// Spreads the displacement of the boundary over the interior of the region.
    ///
    /// The displacement has to be given on the whole boundary, at least along
    /// one axis. Small elements resist more, which protects them near corners.
    pub fn add_smoothing(&self, problem: &mut Problem, region: Region) {
        let stiffness = cell_size().pow(-2.0);
        let gradient = gradient(problem, self.displacement);
        let flux: Tensor = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let symmetric = &gradient[i][j] + &gradient[j][i];
                &stiffness * symmetric
            })
        });
        add_tensor_flux(problem, region, self.displacement, &flux);
    }

    /// The gradient of a vector field with respect to the current position.
    pub fn gradient(&self, problem: &Problem, field: Field) -> Tensor {
        let initial = gradient(problem, field);
        let Deformation {
            volume, cofactor, ..
        } = &self.deformation;
        std::array::from_fn(|i| {
            std::array::from_fn(|j| sum((0..3).map(|k| &initial[i][k] * &cofactor[j][k])) / volume)
        })
    }

    /// Stress in the fluid per current area.
    pub fn stress(
        &self,
        problem: &Problem,
        velocity: Field,
        pressure: Field,
        viscosity: &Expr,
    ) -> Tensor {
        let gradient = self.gradient(problem, velocity);
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let viscous = viscosity * (&gradient[i][j] + &gradient[j][i]);
                if i == j {
                    viscous - pressure.value(0)
                } else {
                    viscous
                }
            })
        })
    }

    /// Stress in the fluid per initial area.
    fn initial_stress(
        &self,
        problem: &Problem,
        velocity: Field,
        pressure: Field,
        viscosity: &Expr,
    ) -> Tensor {
        let stress = self.stress(problem, velocity, pressure, viscosity);
        let cofactor = &self.deformation.cofactor;
        std::array::from_fn(|i| {
            std::array::from_fn(|j| sum((0..3).map(|k| &stress[i][k] * &cofactor[k][j])))
        })
    }

    /// Adds incompressible flow, including its inertia if it changes in time.
    ///
    /// This corresponds to [`add_incompressible_flow`](crate::add_incompressible_flow)
    /// together with [`add_momentum_storage`](crate::add_momentum_storage).
    pub fn add_flow(
        &self,
        problem: &mut Problem,
        region: Region,
        velocity: Field,
        pressure: Field,
        density: &Expr,
        viscosity: &Expr,
    ) {
        let stress = self.initial_stress(problem, velocity, pressure, viscosity);
        add_tensor_flux(problem, region, velocity, &stress);
        let gradient = self.gradient(problem, velocity);
        let dimension = problem.dimension();
        let mass = density * &self.deformation.volume;
        for (i, row) in gradient.iter().enumerate().take(dimension) {
            // The fluid carries momentum only as far as it moves through the mesh.
            let transport = sum((0..dimension).map(|j| {
                let relative = velocity.value(j) - self.displacement.rate(j);
                &row[j] * relative
            }));
            let inertia = &mass * (velocity.rate(i) + transport);
            problem.add_term(region, velocity.value_slot(i), inertia);
        }
        let expansion = sum((0..3).map(|i| gradient[i][i].clone()));
        let continuity = -&self.deformation.volume * expansion;
        problem.add_term(region, pressure.value_slot(0), continuity);
    }
}

/// Lets a fluid and a solid stick together and act on each other.
///
/// `side` is their interface as seen from the fluid. If the mesh of the fluid
/// moves, it follows the solid.
pub fn add_flow_contact(
    problem: &mut Problem,
    side: Region,
    (velocity, pressure, viscosity): (Field, Field, &Expr),
    displacement: Field,
    mesh: Option<&MovingMesh>,
) {
    // The stress of the fluid is the exact force. The additional resistance only
    // acts on what remains of a difference of the velocities.
    const RESISTANCE: f64 = 1e4;
    const ADHESION: f64 = 1e6;
    let stress = match mesh {
        Some(mesh) => mesh.initial_stress(problem, velocity, pressure, viscosity),
        None => crate::flow_stress(problem, velocity, pressure, viscosity),
    };
    let dimension = problem.dimension();
    for (i, row) in stress.iter().enumerate().take(dimension) {
        let traction = sum((0..dimension).map(|j| &row[j] * Expr::normal(j)));
        let slip = velocity.value(i) - displacement.rate(i);
        let force = RESISTANCE * viscosity / cell_size() * slip - traction;
        problem.add_term(side, displacement.value_slot(i), -&force);
        problem.add_term(side, velocity.value_slot(i), force);
        if let Some(mesh) = mesh {
            let gap = mesh.displacement.value(i) - displacement.value(i);
            let adhesion = ADHESION * cell_size().pow(-3.0) * gap;
            problem.add_term(side, mesh.displacement.value_slot(i), adhesion);
        }
    }
}
