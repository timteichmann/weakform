//! Mean flow of a gas in the presence of turbulence.
//!
//! The model of Spalart and Allmaras with a varying density. The gas carries the quantity from
//! which the viscosity follows like a substance, so that it is conserved. The layer at walls must
//! be resolved.

use weakform_fem::{Element, Field, Problem, delayed};
use weakform_symbolic::{Expr, sum};

use crate::compressible::{Gas, GasRegions, ViscousState};
use crate::mixture::Substance;
use crate::turbulence::{Turbulence, TurbulenceModel, ViscosityBalance, damping, distance_from};

/// Turbulence that makes a gas more viscous on average.
#[derive(Clone, Copy, Debug)]
pub struct GasTurbulence {
    /// The density times the quantity of the model.
    pub strength: Field,
    /// The distance from the nearest wall, which is given.
    pub distance: Field,
}

impl GasTurbulence {
    pub fn add_fields(problem: &mut Problem) -> Self {
        GasTurbulence {
            strength: problem.add_field("gas_turbulence", 1, Element::Linear),
            distance: problem.add_field("gas_wall_distance", 1, Element::Linear),
        }
    }

    /// What finds the distances and the first values.
    pub fn start(&self) -> Turbulence {
        Turbulence {
            model: TurbulenceModel::Viscosity,
            strength: self.strength,
            frequency: None,
            distance: self.distance,
            swirl: None,
            is_resolved: true,
        }
    }

    pub fn substance<'a>(&self, flow: Field, gas: &'a Gas) -> Substance<'a> {
        Substance {
            flow,
            gas,
            concentration: self.strength,
            negligible: None,
        }
    }

    /// The viscosity caused by turbulence.
    pub fn eddy_viscosity(&self, viscosity: &Expr) -> Expr {
        let strength = self.strength.value(0).max(&Expr::constant(0.0));
        let ratio = &strength / viscosity;
        strength * damping(&ratio)
    }

    /// Adds the generation, transport and decay of turbulence.
    pub fn add(
        &self,
        problem: &mut Problem,
        place: &GasRegions,
        (flow, gas): (Field, &Gas),
        viscosity: &Expr,
    ) {
        let substance = Substance {
            // Weaker turbulence has no effect. Limits would switch all the time where it changes by
            // orders of magnitude.
            negligible: Some(viscosity.clone()),
            ..self.substance(flow, gas)
        };
        substance.add_transport(problem, place);
        substance.add_storage(problem, place);
        let density = gas.value(flow, 0);
        let kinematic = viscosity / &density;
        let value = self.strength.value(0) / &density;
        let gradient = ViscousState::of(problem, (flow, gas)).velocity_gradient;
        let axes = 0..problem.dimension();
        let pairs = axes.clone().flat_map(|i| (0..i).map(move |j| (i, j)));
        let vorticity = sum(pairs.map(|(i, j)| (&gradient[i][j] - &gradient[j][i]).pow(2.0)));
        // Along each axis, for the quantity per mass.
        let slopes: Vec<Expr> = (substance.diffusion().iter())
            .map(|flux| -flux / &density)
            .collect();
        let former = delayed(&self.strength.value(0)) / &density;
        let balance = ViscosityBalance::new(
            (&value, &former),
            &slopes,
            &vorticity,
            &distance_from(self.distance),
            &kinematic,
        );
        // With a varying density, the diffusion of the model differs from that of a substance.
        let thinning = axes.map(|axis| gas.slope_of_density(flow, axis) * &slopes[axis]);
        let source = &density * balance.source - &balance.diffusivity * sum(thinning);
        for &region in &place.cells {
            problem.add_term(region, self.strength.value_slot(0), -&source);
        }
        substance.add_diffusion(problem, place, &balance.diffusivity);
    }
}
