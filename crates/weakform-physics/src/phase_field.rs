//! Two fluids that do not mix, or parts of a mixture that separate.

use weakform_fem::{Field, Problem, Region};
use weakform_symbolic::{Expr, Graph, Part, Slot, Symbol, sum};

use crate::elasticity::add_force;
use crate::flow::FlowMethod;
use crate::operators::{Tensor, add_flux, add_source, add_tensor_flux, divergence};

/// An interface between two fluids, described by the fraction of the first one.
///
/// The fraction changes from 0 to 1 within a layer of finite thickness, by the equation of
/// Cahn and Hilliard. The interface can therefore break up, merge and move along walls. The
/// fraction and the potential need the same element.
#[derive(Clone, Debug)]
pub struct PhaseField {
    pub fraction: Field,
    /// Energy per volume that a change of the fraction needs.
    pub potential: Field,
    /// Energy of the interface per area. It may depend on other fields.
    pub surface_tension: Expr,
    /// Distance over which the fraction rises from 0.1 to 0.9.
    pub thickness: Expr,
    /// Flux of the fraction per gradient of the potential.
    pub mobility: Expr,
}

/// A flow that has to make room for a fluid that expands.
pub struct GrowingFlow<'a> {
    pub velocity: Field,
    pub pressure: Field,
    pub viscosity: Expr,
    pub method: FlowMethod<'a>,
}

/// Half of the thickness divided by the length scale of the profile, for which the
/// hyperbolic tangent is 0.8.
const HALF_WIDTH: f64 = 1.098_612_288_668_109_8;

impl PhaseField {
    /// The fraction at a distance from the interface, which is positive in the
    /// first fluid.
    pub fn profile(distance: &Expr, thickness: &Expr) -> Expr {
        let argument = 2.0 * HALF_WIDTH * distance / thickness;
        (2.0 * argument).logistic()
    }

    /// The factor of the energy of gradients, `stiffness / 2 |∇c|²`.
    fn stiffness(&self) -> Expr {
        // The profile has the slope (4 HALF_WIDTH / thickness) c (1 - c), and half of
        // the tension comes from the gradients.
        (1.5 / HALF_WIDTH) * &self.surface_tension * &self.thickness
    }

    /// The energy per volume of a mixture without gradients, for a tension of one.
    fn mixing(&self) -> Expr {
        let c = self.fraction.value(0);
        (12.0 * HALF_WIDTH) / &self.thickness * c.pow(2.0) * (1.0 - &c).pow(2.0)
    }

    /// Adds the motion of the interface due to its own tension.
    ///
    /// `stores` is where the amount of the fluids is stored, which is `region` unless
    /// control volumes describe their flow.
    pub fn add_separation(&self, problem: &mut Problem, region: Region, stores: Region) {
        let (fraction, potential) = (self.fraction, self.potential);
        let axes = 0..problem.dimension();
        let flux: Vec<Expr> = axes
            .clone()
            .map(|axis| &self.mobility * potential.derivative(0, axis))
            .collect();
        add_flux(problem, region, fraction, 0, &flux);
        problem.add_term(stores, fraction.value_slot(0), fraction.rate(0));

        let stiffness = self.stiffness();
        let flux: Vec<Expr> = axes
            .map(|axis| -&stiffness * fraction.derivative(0, axis))
            .collect();
        add_flux(problem, region, potential, 0, &flux);
        let symbol = Symbol::Field(fraction.value_slot(0));
        let slope = &self.surface_tension * self.mixing().derivative(symbol);
        problem.add_term(region, potential.value_slot(0), potential.value(0) - slope);
    }

    /// Adds the transport by an incompressible flow and the force on it.
    ///
    /// Returns `false` if the tension depends on something whose gradient is unknown.
    ///
    /// With a linear velocity, the fraction and the potential should be linear as well, so
    /// that the pressure can balance the tension exactly at rest.
    #[must_use]
    pub fn add_flow(
        &self,
        problem: &mut Problem,
        region: Region,
        velocity: Field,
        method: FlowMethod<'_>,
    ) -> bool {
        let fraction = self.fraction;
        let axes = 0..problem.dimension();
        // The last part vanishes for the exact flow. It keeps the amount constant.
        let transport = sum(axes
            .clone()
            .map(|axis| velocity.value(axis) * fraction.derivative(0, axis)))
            + fraction.value(0) * divergence(problem, velocity);
        let capacity = Expr::constant(1.0);
        // How fast differences in each of the fluids disappear.
        let curvature = (24.0 * HALF_WIDTH) * &self.surface_tension / &self.thickness;
        let diffusivity = &self.mobility * curvature;
        match method {
            FlowMethod::Quadratic => {
                problem.add_term(region, fraction.value_slot(0), transport);
            }
            FlowMethod::Linear(flow) => {
                problem.add_term(region, fraction.value_slot(0), transport.clone());
                let excess = transport + fraction.rate(0);
                let factors = (&capacity, &diffusivity);
                flow.stabilize(problem, region, fraction, factors, &excess);
            }
            FlowMethod::Volumes(flow) => {
                flow.add_transport(problem, (fraction, 0), &capacity, &diffusivity, &0.1.into());
            }
        }

        let squares = sum(axes
            .clone()
            .map(|axis| fraction.derivative(0, axis).pow(2.0)));
        let thickness = (0.75 / HALF_WIDTH) * &self.thickness;
        let energy = thickness * squares + self.mixing();
        let mut force = Vec::new();
        for axis in axes {
            let Some(slope) = spatial_derivative(&self.surface_tension, axis) else {
                return false;
            };
            // Where the tension varies, it pulls along the interface.
            force.push(self.potential.value(0) * fraction.derivative(0, axis) + &energy * slope);
        }
        match method {
            FlowMethod::Linear(flow) => flow.add_force(problem, region, &force),
            FlowMethod::Volumes(flow) => flow.add_force(problem, region, &force),
            FlowMethod::Quadratic => add_force(problem, region, velocity, &force),
        }
        true
    }

    /// How much of the interface there is per volume. Its integral over the distance from the
    /// interface is one.
    ///
    /// Only the middle of the interface counts. What evaporates would otherwise grow by itself
    /// wherever a trace of the other fluid varies in space.
    pub fn interface(&self, problem: &Problem) -> Expr {
        let c = self.fraction.value(0);
        let middle = 30.0 * (&c * (1.0 - &c)).pow(2.0);
        middle * self.slope(problem)
    }

    /// The magnitude of the gradient of the fraction, with a derivative also where it is zero.
    fn slope(&self, problem: &Problem) -> Expr {
        /// Slopes of this part of that at the interface count little.
        const FLAT: f64 = 1e-4;
        let slopes = (0..problem.dimension()).map(|axis| self.fraction.derivative(0, axis));
        let square = sum(slopes.map(|slope| slope.pow(2.0)));
        let flat = FLAT / &self.thickness;
        (square + flat.pow(2.0)).sqrt() - flat
    }

    /// Lets the second fluid turn into the first one, `rate` as mass per area of the interface
    /// and time.
    ///
    /// Both have different densities, so that the flow has to make room.
    pub fn add_exchange(
        &self,
        problem: &mut Problem,
        region: Region,
        rate: &Expr,
        densities: &[Expr; 2],
        flow: Option<GrowingFlow<'_>>,
    ) {
        let fraction = self.fraction;
        let supply = rate * self.interface(problem);
        let mut gain = &supply / &densities[0];
        let Some(flow) = flow else {
            add_source(problem, region, fraction, &gain);
            return;
        };
        let slip = self.add_slip(problem, region, rate, densities);
        let growth = &supply / &densities[0] - &supply / &densities[1];
        problem.add_term(region, flow.pressure.value_slot(0), growth.clone());
        // The stress of a fluid that only grows is the same in all directions. The pressure
        // takes it, so that linear elements do not have to balance both.
        let stress = -2.0 * &flow.viscosity * &growth;
        let stress: Tensor = std::array::from_fn(|i| {
            std::array::from_fn(|j| if i == j { stress.clone() } else { 0.0.into() })
        });
        add_tensor_flux(problem, region, flow.velocity, &stress);
        match flow.method {
            FlowMethod::Quadratic => {}
            FlowMethod::Linear(flow) => {
                flow.add_growth(problem, region, &growth);
                let curvature = (24.0 * HALF_WIDTH) * &self.surface_tension / &self.thickness;
                let diffusivity = &self.mobility * curvature;
                let factors = (&Expr::constant(1.0), &diffusivity);
                flow.stabilize(problem, region, fraction, factors, &(slip - &gain));
            }
            FlowMethod::Volumes(flow) => {
                flow.add_growth(problem, region, &growth);
                // What the flow carries does not contain this part.
                gain = gain - fraction.value(0) * growth;
            }
        }
        add_source(problem, region, fraction, &gain);
    }

    /// Lets both fluids move along with the interface.
    ///
    /// The flow gets faster in the middle of the interface, and would otherwise tear it apart
    /// and carry some of the heavy fluid away. This flux makes a flat interface that moves
    /// without a change of its shape an exact solution: with the part
    /// `P` of the exchange up to a fraction `c`, a fluid 1 that does not move relative to the
    /// interface needs the flux `rate (P (1 - c) / density 1 - c (1 - P) / density 2)`.
    ///
    /// Returns the divergence of the flux in a flat interface.
    fn add_slip(
        &self,
        problem: &mut Problem,
        region: Region,
        rate: &Expr,
        densities: &[Expr; 2],
    ) -> Expr {
        let c = self.fraction.value(0);
        // The integral of the weight in `interface`
        let part = c.pow(3.0) * (10.0 - 15.0 * &c + 6.0 * c.pow(2.0));
        let flux = &part * (1.0 - &c) / &densities[0] - &c * (1.0 - &part) / &densities[1];
        // Traces that vary little are not an interface and have no direction.
        let usual = (4.0 * HALF_WIDTH) * &c * (1.0 - &c) / &self.thickness;
        let slope = self.slope(problem);
        let least = (1e-3 / &self.thickness).pow(2.0);
        let direction = 1.25 * &slope / (slope.pow(2.0) + 0.25 * usual.pow(2.0) + least);
        let factor = rate * &flux * &direction;
        let axes = 0..problem.dimension();
        let along: Vec<Expr> = axes
            .map(|axis| -&factor * self.fraction.derivative(0, axis))
            .collect();
        add_flux(problem, region, self.fraction, 0, &along);
        let steepness = flux.derivative(Symbol::Field(self.fraction.value_slot(0)));
        rate * steepness * slope.pow(2.0) * direction
    }

    /// Adds a wall that the interface meets at an angle in radians, measured
    /// through the first fluid.
    pub fn add_wall(&self, problem: &mut Problem, region: Region, angle: &Expr) {
        let c = self.fraction.value(0);
        let pull = 6.0 * &self.surface_tension * angle.cos() * &c * (1.0 - &c);
        problem.add_term(region, self.potential.value_slot(0), pull);
    }
}

/// The derivative along an axis of an expression that depends on the position and
/// on values of fields, or `None` if it depends on derivatives.
fn spatial_derivative(expr: &Expr, axis: usize) -> Option<Expr> {
    let mut graph = Graph::default();
    let id = graph.insert(expr);
    let program = graph.compile(&[id]);
    let mut terms = Vec::new();
    for &symbol in program.symbols() {
        match symbol {
            Symbol::Coordinate(other) if other == axis => terms.push(expr.derivative(symbol)),
            Symbol::Field(slot) if slot.part == Part::Value => {
                let slope = Symbol::Field(Slot {
                    part: Part::Derivative(axis),
                    ..slot
                });
                terms.push(expr.derivative(symbol) * Expr::symbol(slope));
            }
            Symbol::Coordinate(_) | Symbol::Time | Symbol::TimeStep | Symbol::Approach => {}
            Symbol::Domain(_) | Symbol::Boundary(_) => {}
            _ => return None,
        }
    }
    Some(sum(terms))
}
